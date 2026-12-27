# WinQuake pixel parity

How Qrusty Quake draws the same pixels as id Software's WINQUAKE.EXE, why ports built from id's C code don't, and what Qrusty changes on purpose. Written for engine programmers and authors of other ports.

This is the first of five rendering documents. The others are [rendering-color.md](rendering-color.md) (palette, colormap, fog and blending), [rendering-features.md](rendering-features.md) (modern effects), [rendering-culling.md](rendering-culling.md) and [rendering-threads.md](rendering-threads.md). Cvar names, defaults and menu paths are in [cvars.md](cvars.md).

The test demos and screenshots that this document refers to are available for download in v1.0.3's GitHub release.

## Contents

- [Summary](#summary)
- [WinQuake, GPU ports and Qrusty](#winquake-gpu-ports-and-qrusty)
- [What C ports get wrong](#what-c-ports-get-wrong)
- [How Qrusty reproduces it, in frame order](#how-qrusty-reproduces-it-in-frame-order)
- [The x87 control word and chop rounding](#the-x87-control-word-and-chop-rounding)
- [MSVC's evaluation order](#msvcs-evaluation-order)
- [Deliberate differences](#deliberate-differences)
- [Limits and known differences](#limits-and-known-differences)
- [How parity was measured](#how-parity-was-measured)
- [Tried and rejected](#tried-and-rejected)

## Summary

Every software port of WinQuake comes close to the original's look, and every one of them differs from it by a scattering of pixels: a texture seam one column over, a few gun pixels a shade off, a model a light level brighter. The usual explanation is "WinQuake used assembly and the ports use C". That is only partly right. The differences come from specific behaviors, and each can be written in portable C:

- some live in id's assembly: 16-pixel span runs and their arithmetic, the direction alias edges are clipped from, a register that two values share;
- some come from how Microsoft's compiler built the C parts of WINQUAKE.EXE: the FPU rounding mode, the order it evaluated sums and products, the x87's extra precision;
- most of the rest come from modern ports' own changes: interpolated model lighting, rounded network coordinates, animation timing, the sky projection.

Qrusty reproduces them in C, with no assembly and no platform-specific code. With them, the starts of e1m5 and e4m7 match real WINQUAKE.EXE screenshots to the pixel with gcc, clang and tcc, and with WinQuake's 16-bit z-buffer 130 of 132 views on 33 more levels matched exactly. A modified copy of id's own source with no assembly at all reproduces the assembly build on all 3,047 frames of the three stock demos, which shows the differences were never "asm versus C" as such.

Some differences are kept on purpose because WinQuake's behavior there is a bug or a limit: a 32-bit z-buffer, nearest z for surfaces closer than a unit, interpolated light for colored lighting, a guard on shared edges, a different sort for overlapping brush entity faces, and centered particles. They are listed under [Deliberate differences](#deliberate-differences).

## WinQuake, GPU ports and Qrusty

| | WINQUAKE.EXE | Ports built from id's C | GPU ports (QuakeSpasm, Ironwail) | Qrusty |
|---|---|---|---|---|
| World texturing | assembly, perspective-correct every 16 pixels | C, every 8 pixels | the GPU, every pixel | C, every 16 pixels with the assembly's arithmetic |
| FPU rounding while rendering | chop (toward zero), 24-bit precision | round to nearest | not applicable | chop |
| Alias models | assembly transform, clipping and spans | id's C | GPU triangles, shaded in RGB | C in the assembly's order |
| Light on models | nearest lightmap sample | nearest, or interpolated in ports that took QuakeSpasm's code | interpolated | nearest; interpolated only with a .lit file |
| Z-buffer | 16 bits | 16 bits | the GPU's depth buffer | 32 bits |

GPU ports don't try for WinQuake's pixels: the GPU rasterizes, interpolates and filters by its own rules, and lighting is blended in RGB rather than through the colormap. Ironwail's `r_softemu` emulates the 8-bit palette, which gets close to the look but not to the pixels; [rendering-color.md](rendering-color.md) compares that with Qrusty's 8-bit pipeline. The rest of this document is about software renderers.

## What C ports get wrong

The differences against WINQUAKE.EXE are the same in every modern software port tried, which points at what they all share: id's C fallback code and the default floating-point environment. In rough order of how many pixels each costs:

1. **8-pixel spans.** WinQuake's `d_subdiv16` defaults to 1, and the routine it selects, `D_DrawSpans16`, exists only in d_draw16.s. id's C path always uses `D_DrawSpans8`, which corrects perspective every 8 pixels instead of every 16. On the e1m5 screenshot this is 233 of the 271 differing pixels, and about 99% of the difference in the demos.
2. **Rounding mode.** WINQUAKE.EXE renders with the x87 FPU set to chop and 24-bit precision. In id's source `Sys_LowFPPrecision` and `Sys_HighFPPrecision` are empty unless `id386` is set, so a C port renders with round-to-nearest. Every texture coordinate that lands near a texel boundary can come out one texel apart. See [The x87 control word](#the-x87-control-word-and-chop-rounding).
3. **Interpolated model light.** Ports that took `R_LightPoint` from QuakeSpasm use LordHavoc's bilinear interpolation between lightmap samples. WinQuake takes the nearest sample, so the gun and every model get a different light level as soon as they move. Once spans and rounding match, this is about 90% of what is left against the assembly in the demos.
4. **Rounded network coordinates.** id's `MSG_WriteCoord` and `MSG_WriteAngle` truncate. QuakeSpasm rounds, and so do the ports that took its networking. The player then comes to rest up to 1/8 unit from where WinQuake puts them, which shifts the texturing of the whole view: on e2m3 the camera sits at -289.97 instead of WinQuake's -289.84.
5. **The 16-pixel span arithmetic.** Copying 16-pixel runs isn't enough. d_draw16.s keeps 4 more fraction bits in the per-pixel step than 16.16 does, adds the origin term last when it sets up s/z, t/z and 1/z, clamps the end of a run at 4096 (1/16 texel) where id's C clamps at 8, and divides the last, shorter run with a reciprocal table instead of a division.
6. **MSVC's code.** The C parts of WINQUAKE.EXE were compiled by MSVC, which inlined `sin` and `cos` with the angle still in an x87 register and evaluated some dot products and products in its own order. Under chop rounding a one-ulp difference in a gradient can move a whole column of a wall by a texel. See [MSVC's evaluation order](#msvcs-evaluation-order).
7. **x87 precision outside the renderer.** The view position, angles and bob are computed outside `R_RenderView`, where WinQuake runs the x87 at 64-bit precision. On SSE every step rounds to f32, so in motion the view ends up an ulp or so away.
8. **Alias model details.** r_aclipa.s clips triangle edges starting from the upper vertex; id's C starts from the lower one, which only matters under chop. d_polysa.s keeps tfrac and the light level in one register, so a carry out of the light's fraction pokes into tfrac. r_aliasa.s adds the translation term second rather than last. The assembly walks triangles backwards, which decides which of two equal depths wins.
9. **Changes that drift.** Timing frame groups from the first pose's interval and ignoring `syncbase`, as FitzQuake's lerping code does, runs random-sync models in phase. Widening `sadjust` and `tadjust` to floats for huge maps rounds them to 24 bits and adds them before truncating. A sky drawn as a true dome differs from WinQuake's projection on every sky pixel.

## How Qrusty reproduces it, in frame order

The subsections below describe each behavior and where it lives. The diagram shows where in a frame each one runs: the letter next to a function is the subsection that covers it.

```
_Host_Frame
 |-- CL_SendCmd                                         B
 |-- Host_ServerFrame                                   B
 |-- CL_ReadFromServer
 |     '-- CL_RelinkEntities                            A
 '-- SCR_UpdateScreen
       '-- V_RenderView
            |-- V_CalcRefdef                            A
            '-- R_RenderView
                 |-- R_SetupFrame                       A
                 |-- R_MarkLeaves
                 |-- fesetround(FE_TOWARDZERO)          C
                 |-- R_EdgeDrawing
                 |    |-- R_RenderWorld
                 |    |     '-- R_RenderFace
                 |    |          '-- R_EmitFace
                 |    |               |-- R_FaceZi      D
                 |    |               '-- R_EmitEdge    D
                 |    |-- R_DrawBEntitiesOnList
                 |    |     '-- R_RenderBmodelFace      D
                 |    '-- R_ScanEdges
                 |          '-- D_DrawSurfaces
                 |               |-- D_CalcGradients    E
                 |               |-- D_DrawSpans        E
                 |               |-- Turbulent          E
                 |               |-- D_DrawSkyScans     E
                 |               '-- D_DrawZSpans
                 |-- R_DrawEntitiesOnList
                 |     |-- R_DrawAliasEntity            F
                 |     '-- R_DrawSprite                 G
                 |-- R_DrawViewModel                    F
                 |-- R_DrawParticles
                 |-- R_DrawTranslucentModels
                 |-- R_DrawViewModel
                 '-- fesetround(FE_TONEAREST)           C
```

Everything between the two calls marked C runs with chop rounding, on the worker threads too; the rest of the frame rounds to nearest. The deliberate differences sit in the same frame: the shared-edge guard in `R_EmitFace`, the brush entity sort in `R_ScanEdges`, the 32-bit z and the near and far split in `D_DrawZSpans` and every depth-tested span, and particles in `R_DrawParticles`. They are described under [Deliberate differences](#deliberate-differences).

### A. View math

`AngleVectors` (mathlib.h), which `V_CalcRefdef` and `R_SetupFrame` call for the view vectors, keeps the angle in f64 between the multiplication and `sin`/`cos`, and computes the cross terms of `right` and `up` in f64. `CL_RelinkEntities` (cl_main.c) interpolates velocity, origins and angle deltas in f64, and `V_CalcBob`, `V_CalcRoll` and the view height in `V_CalcRefdef` (view.c) do the same. None of this runs per pixel. It stands in for the x87's 64-bit precision, which is what WinQuake runs with outside `R_RenderView` (see [The x87 control word](#the-x87-control-word-and-chop-rounding)).

### B. Network coordinates

On a local game with protocol 15, `SV_SpawnServer` (sv_main.c) and `CL_ParseServerInfo` (cl_parse.c) set `PRFL_TRUNCATE`, and `MSG_WriteCoord` and `MSG_WriteAngle` (common.c) then truncate like id's, both in what the server sends each frame and in the view angles the client sends with its moves. The flag is never sent, since protocol 15 has no flags on the wire, so the format is unchanged. Protocols 666 and 999 keep rounding. The default protocol is 999, so a comparison needs `sv_protocol 15`; the stock demos are protocol 15 already.

### C. Rounding mode

`R_RenderView` (r_main.c) calls `fesetround(FE_TOWARDZERO)` right after `R_MarkLeaves`, where WinQuake calls `Sys_LowFPPrecision`, and `fesetround(FE_TONEAREST)` at its end, where WinQuake calls `Sys_HighFPPrecision`. With `r_threads`, `R_ThreadsFPEnv` (r_thread.c) takes the environment once per frame, and `R_RunBand` and `R_RunJob` install it on a worker before it draws. A target without `FE_TOWARDZERO` keeps rounding to nearest. The DOS build has no fenv.h, and sysincludes.h maps the calls onto `_control87` with only the rounding control bits.

### D. World faces and edges

`R_FaceZi` (r_draw.c) computes a face's 1/z gradients for the edge list and the occlusion fill, and `R_RenderBmodelFace` does the same for brush entity faces. Both take the plane's dot product from `R_PlaneDot`, which adds the x term last, and multiply in the order MSVC did, which is a different order in each of the two functions.

`R_EmitEdge` projects edges as id's C does, with `Q_ceil` for the vertical extents, in chop rounding. It doesn't copy the assembly's ceil mode, see [Limits](#limits-and-known-differences).

### E. Surfaces and spans

`D_CalcGradients` (d_edge.c) sets up s/z and t/z as id's C does. Its texture offsets come from `D_Adjust`: the dot product in MSVC's order, `(y + z) + x`, truncated to 16.16, the texturemins subtracted as an integer and the texinfo offset added, as id's C did, in s64 so huge maps don't overflow before the terms cancel. The sum goes through f64 before it is rounded to f32: x87 loaded the integer exactly and rounded only the sum, and rounding toward zero to 53 bits and then to 24 gives the same as rounding to 24 at once. Water and other tiled faces start from WinQuake's -8192 mins and then subtract whole tiles of the real texturemins, which gives the same texels.

`D_DrawSpans` (d_scan.c) draws every span type through one walker, `D_SpanWalkBegin`, `D_SpanWalkNextChunk` and `D_SpanWalkEvalEnd`, called with a shift of 4: perspective is corrected every 16 pixels. `D_SpanWalkBegin` adds the origin last, `(du*stepu + dv*stepv) + origin`, as d_draw16.s does. For non-dithered `SPAN_NORMAL`, the only type WinQuake had assembly for, `D_DrawSpansImpl` passes `fine = 4`:

- The step of a full run keeps the 4 bits that `>> 4` would drop, and the cursor in `D_SpanChunkNormal` runs in 12.20 and indexes the texture with `>> 20`. 12.20 holds 4,095 texels, more than any surface cache block.
- `D_SpanWalkEvalEnd` clamps the end of a run at 4096 instead of 16.
- `D_StepDiv` divides the last run with `reciprocal_table_16`, copied from d_varsa.s.

The other span types (cutouts, translucent spans, skyboxes, water, dithered spans) have no assembly to match and keep a plain division and, where their coordinates are clamped, a clamp at 16.

`D_Sky_uv_To_st` (d_sky.c) uses WinQuake's projection when `fov` is 90 and `r_fovmode` is 0, and a true dome otherwise.

### F. Alias models

`R_SetupAliasFrame` (r_alias.c) picks a frame group's pose from `cl.time + syncbase` and each pose's own interval, as WinQuake's `R_AliasSetupFrame` did; `Mod_LoadAliasGroup` (model.c) keeps every interval. Lerping still times itself from the first interval.

`R_LightPoint` and `RecursiveLightPoint` (r_light.c) take the nearest lightmap sample, and sum the light styles as integers before the shift, as WinQuake did. LordHavoc's interpolation only runs when a .lit file is loaded and `r_rgblighting` is on.

`R_AliasDot` (r_alias.c) evaluates `((v0*t0 + t3) + v1*t1) + v2*t2`, the order of r_aliasa.s, for the transform in `R_AliasTransformAndProjectFinalVerts`.

`R_AliasClipEdge` (r_aclip.c), which the four screen-edge clips share, starts from the upper vertex, as r_aclipa.s does.

`D_DrawSubdiv` and `D_DrawNonSubdivImpl` (d_polyse.c) walk the triangles from last to first, as d_polysa.s does. `D_PolysetCalcGradients` rounds the light steps up with `Q_ceil`, which is the same as the assembly's `fistp` in ceil mode.

Far models are drawn as WinQuake drew them, with the same known quirk. A model that needs no clipping and whose bounding box is deeper in the view than `r_aliastransbase` plus `r_aliastransadj` times the model's size field, both scaled with the view's size (200 units at 320x152 and `fov 90`, about 650 at 960x540), goes to `D_DrawSubdiv`. Its recursive fill plots the points it splits off but not the corners, so `D_PolysetDrawFinalVerts` plots every vertex as a point, including vertices no triangle with any area uses. A model that hides a part by collapsing its vertices onto one point then shows a dot there, but only beyond that depth. id1's zombie and player collapse a few vertices in some poses. An effect built from many such models shows a layer of dots at each base height. The rain in qbj3's start map is one: 480 models of thin streaks in two stacked layers, each resting collapsed at its base between drops, so beyond that depth the drops seem to land on the floor and on an invisible floor about 8 meters above it. GPU ports draw nothing for a triangle with no area.

`D_PolysetDrawSpan` (d_polyse.c) keeps tfrac in the top 16 bits and light in the bottom 16 bits of one u32, `tl`, so a carry out of the light goes into tfrac as it does in `%edx` in d_polysa.s, and the carry out of tfrac is the step to the next skin row:

```c
u32 tl = ((u32)span->tfrac << 16) | (light & 0xFFFF);
...
u32 tlold = tl;
tl += tlstep;
s32 tcarry = tl < tlold;
ptex += skinwidth & -tcarry;
```

The mask instead of a branch is deliberate, see [Tried and rejected](#tried-and-rejected).

### G. Sprites

`D_SpriteDrawSpans` (d_sprite.c) keeps id's C stepping in 8-pixel runs. d_spr8.s's stepping changes no pixel over 1,063 sprite draws in the demos, so it isn't copied. Particles are a deliberate difference, see [Particles](#particles).

## The x87 control word and chop rounding

WinQuake's sys_wina.s builds three x87 control words at startup in `Sys_SetFPCW`:

| Word | Rounding | Precision | Used |
|---|---|---|---|
| `full_cw` | nearest | 64 bits | everywhere outside the renderer (`Sys_HighFPPrecision`) |
| `single_cw` | chop | 24 bits | from `Sys_LowFPPrecision`, after `R_MarkLeaves`, to the end of `R_RenderView` |
| `ceil_cw` | up | 24 bits | inside r_drawa.s's `R_EmitEdge` and around two `fistp` in d_polysa.s |

The comment in id's `R_RenderView` gives the reason: "make FDIV fast" (single precision divides faster on a Pentium), and chop so the refresh area setup matches screen.c. Logged from inside WINQUAKE.EXE, the control word reads 0xC7F, chop and 24 bits, in every renderer call.

Qrusty sets only the rounding direction. On x86-64 SSE every f32 operation already rounds to 24 bits, as the x87 did at 24-bit precision. Where id's C has a double temporary that ends in an f32, such as `lzi0 = 1.0 / transformed[2]`, SSE rounds toward zero twice, to 53 bits and then to 24, which gives the same result as the x87's single rounding toward zero. Where a chain of double operations runs before the final f32, it doesn't, which is one reason the renderer keeps id's f32 types and the view math uses f64 only outside the chop region.

The rounding mode has to be set only where WinQuake set it. The view math, the client and the server run in nearest, and the renderer's constants are folded by the compiler at nearest, as MSVC folded them. A build with `-frounding-math` stops gcc from folding them and evaluates them under chop at run time instead; that alone brings back 41 differing gun pixels on the e1m5 screenshot.

`Q_ceil` and `Q_floor` (mathlib.h), which replace libm's `ceilf` and `floorf` in the renderer, don't depend on the mode: `(s32)x` truncates in any mode and `(f32)i < x` is exact. They match `(s32)ceilf` and `(s32)floorf` on every f32 below 2^31 under nearest and chop, in x86-64, i386 SSE2 and x87 builds. Only `HLRipple`'s per-pixel chain keeps `floorf` on x86-64 and aarch64, where libm's is a single rounding instruction and the inline version's longer dependency chain costs 1.2%.

## MSVC's evaluation order

With everything above in place, a wall at the start of e4m7 still differed from WinQuake by one whole column (column 94). The assembly isn't involved: WINQUAKE.EXE's C code was compiled by MSVC, and it doesn't do what a gcc build of the same source does. Under chop, a d_sdivzstepu that comes out as a tiny negative number instead of a tiny positive one drops sdivz by one ulp per 16-pixel run. That can move s across a texel boundary, and a vertical wall has one s per screen column, so the whole column flips.

The orders below were read from the EXE's disassembly (`objdump -d -M intel`; the EXE is stripped):

- **`AngleVectors`**: MSVC inlines `fsin` and `fcos` and keeps the angle in an x87 register, so it is never rounded to f32. In f32, 90 degrees in radians is slightly more than pi/2 and its cosine is -4.37e-8; kept in f64 it is 6.12e-17. For a view along an axis that tiny term is a whole component of a view vector, and under chop its sign decides which way everything built from it rounds. Qrusty keeps the angle in f64.
- **World faces** (`R_FaceZi`): the plane's dot product adds x last, `(z + y) + x`, and the gradients are `(p_normal[0] * distinv) * xscaleinv`.
- **Brush entity faces** (`R_RenderBmodelFace`): the same dot product, `(y + z) + x` in the EXE, which is the same value since only the term added last matters; the gradients are `(xscaleinv * distinv) * p_normal[0]`.
- **`D_CalcGradients`**: the texture offset's dot product is `(y + z) + x` (`D_Adjust`).

Sums and products of the same terms in another order differ in their last bit, and under chop that bit doesn't average out. Other sites in WINQUAKE.EXE surely differ from gcc's order too; these four were the ones the screenshots needed, and each other site would have to be read from the disassembly the same way.

## Deliberate differences

### 32-bit z-buffer

WinQuake's z-buffer holds the top 16 bits of 1/z * 0x8000 * 0x10000, so one step covers z*z/32768 units: about 88 units at 1700. Alias models, sprites and particles draw on equal z, so anything up to a step behind a wall shows through it: a torch flame 1700 units away and less than 88 units behind a wall stores the same z as the wall and draws over it.

Qrusty's `d_pzbuffer` and `zspantable` are s32 and keep the whole value every rasterizer already computes; every `>> 16` before a z compare or store is gone. Models still draw on equal z (`>=`), but at 16 more bits a tie is rare. Fog takes `zb >> 16` for its tables, and sky marks are a u64 of frame and z, see [rendering-color.md](rendering-color.md).

- **On stock content** (640x480, demos 1-3): about 2-3 alias span pixels a frame that WinQuake would draw over walls or other entities are rejected. Of the far models drawn as points, 6-9% of z tests flip, 99% of them against the model's own points: the nearest point wins instead of the last one drawn. Particles change by 1-2 pixels a frame, sprites and translucent water by a negligible amount.
- **Cost:** `D_DrawZSpans` writes twice the bytes. Skipping the world z fill entirely, an upper bound on what any narrower buffer could save, gives +15% at 1080p and +25% at 4K on one thread.

### Surfaces closer than a unit

1/z * 0x8000 * 0x10000 outgrows s32 about a unit from the eye. x86's float-to-int conversion then returns INT_MIN, the farthest z there is, and stepping from it wraps into garbage. id's C has no guard. d_draw.s's `D_DrawZSpans` clamps a span whose 1/z starts above 0.5, two units away, to 0.5 with no step for the rest of the surface. ARM's conversion saturates, so the overflow is x86-only.

Qrusty does neither. `D_ZiSplitView` (d_scan.c) checks once per surface whether 1/z can reach `ZI_NEAR` (1 - 1/256) or fall below `ZI_FAR` (-0.5) anywhere in the view. Only then does `D_SplitDepth` cut each span into the pixels it steps, the near ones, which take INT32_MAX, and the far ones past the plane's vanishing line, which take the background's z (`ZI_BACKGROUND`, -0.9): behind everything and not fogged. The pixel whose step lands in a cut part goes with it, so stepping the rest stays in range, and `D_ZiStep` clamps the steps. This covers the z writes of solid and cutout surfaces, the depth tests of cutout and translucent spans, and water. Sprites leave their near pixels out (`D_SpriteDrawSpans`).

- **Why not the assembly's clamp:** leaving it out makes 1,594 pixels of difference in 2 of the 3,047 demo frames, the two where the eye crosses the water in demo2, which isn't worth copying. It also only covers surfaces' z writes, not the depth tests of the cutout and translucent spans Qrusty adds.
- **Why the split:** without it, walking right up against a brush entity the player can pass through (a func_illusionary, say) until the eye is under a unit from its face shows every entity behind the brush over it, even those behind walls, as if the walls weren't there; a little further in the face is clipped away, a little further back it's drawn normally. Diving into opaque water does the same for the one frame in which the eye crosses the surface. Fog takes those pixels as fully fogged too.
- **Effect:** a surface under a unit away hides the gun too, as the view model's 3x z boost can't reach INT32_MAX. That matches what is shown 1.5 to 3 units back.
- **Cost:** under 0.1% of instructions.

### The eye on a liquid's surface

WinQuake leaves out every face whose plane is within 0.01 units of the eye (`BACKFACE_EPSILON`), and a little further off its near clip, also at 0.01, cuts into the face. A wall seen that edge-on has no width to miss, but the eye can go through a liquid's surface, and in a frame that catches it that close the whole surface is gone: the void shows on maps vised for opaque water, and on others the view goes straight through the liquid. The 1/32 that `V_CalcRefdef` adds to the view origin, id's own guard against this, holds for an eye at rest, but swimming, view bob and stair smoothing can still bring the eye there. Over many levels played at 72 fps it happened once in about 46 crossings.

Before a frame is drawn, `V_OffLiquids` (view.c) follows the BSP down to the eye and moves it, and the gun with it, to 0.03 units from the plane of any world liquid on the way that is closer, on the side the eye is already on. A frame in which that happens doesn't match WinQuake's.

- **Why not without the 0.01:** the surface is drawn then, but the near clip still cuts a hole in it.
- **Why 0.03:** it's under 1/32, so an eye at rest stays where WinQuake has it, and far enough for the near clip to miss the surface up to about `fov 130` on a 4:3 screen, whichever way the eye looks.
- **What's left:** liquids on brush entities follow the same rule (`R_BmodelFaceFront`) and can still go missing for a frame.
- **Effect:** none in the stock demos, where the eye never comes that close in any frame, not even crossing the water in demo2.

### Light sampling

Without a .lit file Qrusty samples like WinQuake, see above. The other differences in `R_LightPoint` and `RecursiveLightPoint` (r_light.c) change models only where a .lit is in use, where WinQuake finds no light, or right on a sample boundary:

- **Colored light is interpolated.** With a .lit file and `r_rgblighting` on, the four nearest samples are blended per channel (LordHavoc's code, from QuakeSpasm). Models then change brightness smoothly; without a .lit they step as in WinQuake.
- **Light above 255 isn't clamped.** Light styles add up ('m' is 264/256, 'z' 550/256, several styles stack), so values over 255 are normal; WinQuake doesn't clamp them either, and `R_ClampAliasLighting` (r_main.c) applies WinQuake's 128 and 192 limits afterwards. Anything that uses `lightcolor` as a 0-255 channel clamps it itself, as `D_GetRGBPix` does.
- **No samples doesn't mean black.** WinQuake returns 0 when the ray hits a lightmapped surface with no samples. Qrusty keeps looking up to 8 units further for a face that has them. Where a map has overlapping faces in the same spot, some with light samples and some without, a model standing over them would otherwise turn pitch black in a well-lit room.
- **Sample coordinates in f64.** `RecursiveLightPoint` computes where the ray hits the lightmap in f64, ericw's change from QuakeSpasm: in f32 on SSE, a monster standing in the dark could be lit up. WinQuake computed it at 24-bit precision under chop, so a point right on a sample boundary can take the neighboring sample.
- **Further and twice.** The ray reaches 8192 units down instead of 2048 (FitzQuake's change), and when the first sample is 0, `R_SetupAliasEntityLighting` (r_main.c) tries again at half the model's height. `r_ambient` is applied after both, by `R_WithAmbient`, where WinQuake applied it inside `R_LightPoint`.

### Shared-edge guard

WinQuake emits a world edge once and reuses it for the next face that walks the same `medge_t` in the frame. `R_EmitCachedEdge` files the second face in whichever of the edge's two surface slots is free, without checking which way that face walks it. That is only right when the second face walks the edge the other way, so that the edge leads one face and trails the other. When two faces walk it the same way (flush or overlapping faces: decal brushes, grates and fences on walls, which modern maps have far more of) or a third face uses it, a surface is filed on the wrong side, and a face whose trailing edge was filed as leading never closes its spans, which then run to the screen's right edge.

Qrusty records the direction of the face that created the edge in `edge_t.rev` (`r_edgerev`, stored by `R_EmitEdge`), and `R_EmitFace` (r_draw.c) reuses an edge only when the new face walks it the other way and a slot is still free. Otherwise the face gets an `edge_t` of its own, as an uncached edge does. The guard changes the picture only where WinQuake files an edge wrongly; the stock screenshots match with it.

### Brush entity faces on the same key

Brush entity surfaces in the same leaf share a BSP key, so the edge sort has to compare their depth. WinQuake takes faces whose 1/z at the edge is within 1% (id's C, 0.99/1.01) or 0.1% (r_edgea.s, 0.999/1.001) of each other as meeting at the edge, and goes by their slopes. For parallel faces the slopes only depend on which side they're seen from, so the far one could win. `R_BmodelSurfInFront` (r_edge.c) compares the two planes' 1/z one pixel to the right of the edge instead, which gives the gap between parallel faces and lets the slopes decide for faces that do meet. In the stock demos this makes 749 pixels of difference over 3,047 frames.

Both keep that order up to the next edge, so where faces of two brush entities pass through each other between edges, WinQuake shows the wrong one and the seam steps along the faces' edges. Qrusty also puts the nearer face in front at the pixel where their planes cross, for entities whose bounding boxes overlap ([rendering-culling.md](rendering-culling.md#faces-that-cross)). No such faces cross in the stock demos: they render the same with and without it, at 320x200 as at 1920x1080.

### Particles

WinQuake draws a particle's square from its projected point to the right and down, and drops any particle whose square would reach past the right or bottom of the view. Qrusty centers the square on the point and clips it to the view (`D_DrawParticle`, d_part.c), so particles show along every edge and large particles at high resolutions sit where they should. This is the largest difference left in the demos: with WinQuake's placement they differ from the assembly reference by 0.9 pixels a frame instead of 7.2, about 19,000 pixels over 3,047 frames.

### Smaller ones

- **Sky at other fields of view** is a true dome; WinQuake's projection centers on the screen rather than the view and has no pixel aspect. Its formula is used at `fov 90` with `r_fovmode 0` only.
- **Alias edges clipped at the near plane** start from the unclipped vertex (`R_Alias_clip_z`). WinQuake's C, which WINQUAKE.EXE also uses for this clip, compares the screen y of both ends, but the clipped vertex is never projected, so its y is whatever an earlier model left there. The direction, and under chop the clipped vertex's s and t, then change with unrelated code.
- **Alias span light is clamped** to the colormap at both ends of a span (`D_PolysetClampSpanLight`). The rounded-up light steps can overshoot by about one per pixel, which on long spans at high resolutions reads outside the colormap.
- **Brush entity fragments that lie in a world node's plane** are drawn with that node's key instead of being dropped into the solid side. Among stock maps only e3m1 has them, 465 fragments, and it looks the same either way.
- **Sprite frames** start at the frame's own origin; WinQuake centered them, which cuts off frames with an off-center origin. Every stock sprite is centered, so nothing changes for them.
- **`r_rebuildmips 2`**, the default, rebuilds the mips of textures that need it: cutouts, fullbrights that only exist in the mips, empty mips. None of the 1,981 textures in the 51 maps of the stock pak0 and pak1 (v1.06) qualifies, nor has clobbered mips, so stock maps render as with 0.

Things Qrusty adds that are off by default, or don't apply to stock maps, change nothing here: dithered texture filtering (`r_dithertex`), lerping (`r_lerpmodels`, `r_lerpmove`, `r_lerplightstyles`), colored light, fog, translucency, skyboxes and the culling options, which default to Auto and are off on BSP29 maps. `r_threads` draws the same picture at any count, see [rendering-threads.md](rendering-threads.md).

## Limits and known differences

What still differs from WINQUAKE.EXE, or was never measured:

- **`R_EmitEdge`'s ceil mode.** r_drawa.s switches the x87 to round up for the whole edge projection, and the edge step and position are computed in f32 there. Qrusty projects under chop and steps in f64, as the code it started from did. Ceil rounding would save 65 pixels over the 3,047 demo frames but needs a rounding mode switch per edge; f32 stepping without it matches slightly worse.
- **Unexplained remainder.** After everything above, 438 pixels over the 3,047 demo frames are left against the assembly reference, the largest 98 pixels on a monster in demo2, and 2 of 132 level views differ. Some of it is a one-ulp roll error that depends on where gcc's x87 code spills registers in the reference build, so copying it would copy that build, not WinQuake.
- **The view math is close, not exact.** f64 has 53 bits where the x87 had 64, and libm's `sin` and `cos` aren't `fsin` and `fcos`.
- **Other MSVC orders.** Only the sites the screenshots needed were read from the disassembly.
- **Fused multiply-add.** gcc in its default GNU mode, and clang, contract `a*b + c` into one fused instruction where the target has one: on arm64 always, on x86-64 only with `-march` levels that include FMA. A fused operation rounds once instead of twice, so under chop the results move. An arm64 -O3 build of r_draw.c, d_edge.c, d_scan.c and r_alias.c has several hundred fused instructions. `-ffp-contract=off` would prevent it; no arm64 build has been compared with WinQuake.
- **Targets that can't round toward zero.** WebAssembly only rounds to nearest, and Emscripten's `fesetround` does nothing, so the web build renders in nearest. The same goes for any target whose fenv.h lacks `FE_TOWARDZERO`.
- **x87 builds.** 32-bit builds without SSE and the DOS build run the renderer on the x87 at the C library's default precision, with gcc's own register spills. They were never compared.
- **Only x86-64 Linux builds were measured**, with gcc, clang and tcc. MSVC and MinGW Windows builds weren't, and WINQUAKE.EXE itself only ran under Wine and Proton, never on Windows or DOS.

## How parity was measured

**The reference** is the real WINQUAKE.EXE (553,472 bytes, MD5 0b62b82dea48408f45369e1fab53eb0c) with the original id1 pak files (v1.06), run under Wine or Proton. Its screenshots of the e1m5 and e4m7 starts, the PCX files its own `screenshot` command saved, are in the test archive, qrustyquake-testdemos.zip, as winquake-e1m5.pcx and winquake-e4m7.pcx. Headless runs used a private Xvfb display with a 320x200 root window, which gives the EXE a 320x200 mode; `screenshot` writes a PCX, and `quit` hangs under Wine, so runs end on a timeout. Recent Wine builds don't reproduce the level views: under Wine 11.22 and GE-Proton 11-7 the EXE's own pictures differ from each other after the scripted turns (light style phases, sky, texture rows on near walls), while views before any turn still match. The cause is on the EXE's side, most likely how these builds leave the x87 control word, but it isn't confirmed.

**Reference builds.** A copy of id's source (the .c, .h and .s files, CRLF stripped) built with `gcc -m32 -O2 -std=gnu89 -fcommon -fno-pie -no-pie -mno-sse -mfpmath=387`, the null video, sound, CD, input and network drivers, and `vid.aspect` set to 320x200's value, matches WinQuake's screenshots. Renaming one assembly symbol in a temporary copy of a .s file swaps that routine back to id's C, which attributes differing pixels to modules, and the per-module counts add up to the total exactly. A variant with MSVC's orders matched both screenshots. The demo figures are against these gcc builds; only the screenshots and the level views are against WINQUAKE.EXE itself.

**Reading the EXE's inputs.** Nudging one value until the pixels match proves nothing if that value isn't the only thing wrong: the e4m7 column was first blamed on the control word being reset to nearest, which only happened to move `sadjust` the right way. What settles it is logging the real inputs from the EXE: a copy with a writable .text section and stubs in the slack at its end that call `Con_Printf` from `D_CalcGradients`, `R_RenderFace` and `R_RenderBmodelFace`, logged with `-condebug`.

**Making runs repeatable:**

- Pin `rand` in every build compared. A muzzle flash's radius is `200 + (rand() & 31)`, so whole walls change light between runs. With the EXE's `rand` patched to return a constant, two EXE runs are 0 pixels apart.
- Fixed time: `+host_framerate 0.05 +scr_conspeed 9999999 +scr_centertime 0`. The console slide, `V_DriftPitch` and damage kick otherwise run on real time.
- God mode and notarget (`FL_GODMODE | FL_NOTARGET`), or damage kick tilts the view. id's engine has no `nomonsters`.
- The EXE's `screenshot` saves the frame on screen and the port's saves the next one, so the EXE needs one extra `wait` before each shot and the port one after. Out of step by a frame, light and water differ in rings that look like moire.
- PCX files have no palette shift, so the port's side runs with `V_UpdatePalette` disabled.
- Before trusting a comparison, compare two runs of the same build, and the reference build with itself: both must be 0.

**Settings.** 320x200, `fov 90`, `r_fovmode 0`, `sv_protocol 15` for map starts, Classic HUD (`hudstyle 0`), `crosshair 0` (WinQuake's shots have none), and `r_dithertex`, `r_lerpmodels`, `r_lerpmove` and `r_lerplightstyles` at their default 0. e4m7's start has a few pixels that change with time: the port's frame matches 3 seconds into the map, and at 2 seconds two pixels differ. The demo runs also turned off settings that don't affect stock maps (colored light, lit water, sky fog, liquid and particle alpha).

**Results:**

| Comparison | Result |
|---|---|
| e1m5 and e4m7 starts, against WINQUAKE.EXE screenshots | 0 pixels with gcc, clang and tcc |
| 33 stock levels not in the demos or screenshots, 4 views each, against WINQUAKE.EXE | 130 of 132 views exact |
| stock demos 1-3, 3,047 frames, against the gcc assembly build | 7.2 pixels a frame, 2,484 frames exact; with WinQuake's particle placement 0.9 pixels a frame, 2,785 frames exact |
| modified id C source with no assembly, against the assembly build | 3,047 of 3,047 frames exact, and the e1m5 screenshot |

The level views and demo figures were taken with WinQuake's 16-bit z-buffer. The 32-bit one changes 604 pixels over 152 views of 38 stock levels, and a few pixels a frame in the demos, see [32-bit z-buffer](#32-bit-z-buffer).

Speed was measured with `perf stat -e instructions:u`, pinned to one performance core: cycle counts wobble by about 2%, instruction counts by about 0.01%.

## Tried and rejected

- **The assembly's z clamp** (1/z above 0.5): two one-frame flickers in 3,047 frames weren't worth it. The near and far split replaced the problem it solved, on every path.
- **`R_EmitEdge` in ceil mode**: 65 pixels over the demos for a mode switch per edge. **f32 edge stepping** without it was slightly worse.
- **d_spr8.s sprite stepping**: no pixel changed over 1,063 sprite draws.
- **A 64-bit texture cursor for the 12.20 stepping** cost 0.6-5%, and moving the 12.20 path into a function of its own cost 8.5% more instructions: gcc fully unrolls `D_SpanChunkNormal`'s loop into straight-line code, about 11 instructions a pixel, and that shape breaks easily. The version in the tree only changes shift amounts and costs 0.04% on demo1 at 1080p.
- **The light carry by hand**: adding the carry from light into tfrac explicitly cost 0.6% at 1080p, and a branch on tfrac's carry lost a conditional move, 0.4% cycles. The shared u32 with the mask is level.
- **Copying gcc's x87 spills** to fix the last one-ulp roll error would match the reference build, not WinQuake.
- **Skipping the points of collapsed vertices** on the far model path (a per-pose flag at load, then leaving out vertices that no triangle with area uses): it removes the stray dots, but it also changes far zombies and players against WinQuake.
- **A 16-bit float-like z code** instead of 32 bits (int to float, the bits above 12, about 2^-11 relative precision; write side only): 3% slower at 1080p on one thread, level with 8 threads, 11-12% faster at 4K. Every z reader would also pay to decode, which wasn't counted. Not built.
