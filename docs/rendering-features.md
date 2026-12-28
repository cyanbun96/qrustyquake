# Modern effects in software

What Qrusty Quake draws beyond WinQuake, and how it does each effect in Quake's 256-color palette: fog, colored light, translucency, cutouts, skyboxes, Half-Life water, dithered textures, rebuilt mipmaps, particles, custom palettes, entity scale and interpolation. Written for players and mappers first. Each feature says what it looks like in GPU ports and here, what a map or mod has to provide, its settings, its limits and costs, and then, briefly, how it works.

This is the third of five rendering documents. [rendering-parity.md](rendering-parity.md) covers matching WINQUAKE.EXE's pixels, [rendering-color.md](rendering-color.md) the color tables and dithers that every effect here is built on, [rendering-culling.md](rendering-culling.md) and [rendering-threads.md](rendering-threads.md) the rest. Cvar names, defaults and menu paths are in [cvars.md](cvars.md).

## Contents

- [Summary](#summary)
- [WinQuake, GPU ports and Qrusty](#winquake-gpu-ports-and-qrusty)
- [What a map or mod can provide](#what-a-map-or-mod-can-provide)
- [The frame, in drawing order](#the-frame-in-drawing-order)
- [A. Fog](#a-fog)
- [B. Colored light and lit water](#b-colored-light-and-lit-water)
- [C. Translucent liquids](#c-translucent-liquids)
- [D. Translucent entities](#d-translucent-entities)
- [E. Cutouts](#e-cutouts)
- [F. Skies and skyboxes](#f-skies-and-skyboxes)
- [G. Half-Life water](#g-half-life-water)
- [H. Dithered texture filtering](#h-dithered-texture-filtering)
- [I. Rebuilt mipmaps](#i-rebuilt-mipmaps)
- [J. Particles](#j-particles)
- [K. Custom palettes and layers](#k-custom-palettes-and-layers)
- [L. Entity scale](#l-entity-scale)
- [M. Interpolation](#m-interpolation)
- [Tried and rejected](#tried-and-rejected)

## Summary

Maps and mods made since the 2000s expect more than WinQuake can draw: fog, colored light from .lit files, see-through water, windows and fences, skyboxes, models of any size. GPU ports such as QuakeSpasm and Ironwail draw them in RGB with the GPU's blending and filtering. A software renderer that keeps Quake's look has only 256 colors to do it in.

Qrusty draws every one of them inside the palette, in portable C, without an RGB buffer. Mixing goes through tables built from the palette, and where the nearest palette color isn't close enough, two colors are dithered so that their average is. The rest of the work is in following the same rules as the GPU ports, so that maps look the way their authors saw them in QuakeSpasm or Ironwail:

- the same worldspawn keys, files and QuakeC fields: `fog`, `skyfog`, `sky`, `wateralpha` and the other liquid keys, `alpha`, `scale`, `.lit` files, `gfx/env` skyboxes, `{` textures and MF_HOLEY models;
- the same fog curve, fog commands and fades as Ironwail, and the same sky fog;
- the same check as QuakeSpasm for whether a map was compiled for translucent water;
- the same order as GL for fog on translucent surfaces: each layer fogged by its own depth.

Where Qrusty differs, the section says so, and most of the differences come from the palette: colors it doesn't have, a few more steps between fog levels, one light color per model. With every effect off (the Graphics menu's Classic preset), the picture is WinQuake's, see [rendering-parity.md](rendering-parity.md).

## WinQuake, GPU ports and Qrusty

| | WINQUAKE.EXE | GPU ports (QuakeSpasm, Ironwail) | Qrusty |
|---|---|---|---|
| Fog | none | per pixel in RGB; along the view axis in QuakeSpasm, by distance from the eye in Ironwail | Ironwail's curve per pixel, each level a dither of two palette colors; radial or planar |
| Sky fog | none | the sky mixed toward the fog color by `r_skyfog` | the same amount, a dithered pair for each sky color |
| Colored light | none | RGB lightmaps times the texture | a colormap row per channel, matched to the palette; one tint per model |
| Lit water | none | lightmaps on liquids | light per texel, applied per pixel after the warp |
| Translucent liquids | none | GPU blending on maps vised for it | a mixing table or a Bayer stipple, with QuakeSpasm's vis check |
| Translucent entities | none | GPU blending; Ironwail's order-independent transparency | the mixing table or the stipple; models, the weapon, brush entities, particles |
| Cutouts | sprites only | alpha test on `{` textures and MF_HOLEY models | index 255 left out on `{` textures, MF_HOLEY models and sprites |
| Classic skies | the last sky texture loaded, for all | QuakeSpasm: the last one loaded; Ironwail: one per texture | one per texture, optionally scrolled by fractions of a texel |
| Skyboxes | none | RGB images; Ironwail reads PNG, TGA and JPG | dithered to the palette when they load; PNG with SDL 3.4, and TGA |
| Liquid warp | Quake's sine warp | Quake's warp | Quake's, or Half-Life-style waves and ripples |
| Texture filtering | nearest | nearest or linear (`gl_texturemode`) | nearest, or Unreal-style dithered |
| Mipmaps | the map compiler's | built by the engine from the full-size texture | the compiler's, rebuilt where they're broken |
| Particles | squares, sized by distance | textured quads, round or square (`r_particles`) | squares or circles, any size, translucent |
| Custom palettes | gfx/palette.lmp | gfx/palette.lmp | also per map, per mod and per player, and one for the UI |
| Entity scale | none | models, sprites and (Ironwail) brush entities | models and sprites |
| Interpolation | none | on by default | Mark V's, off by default |

## What a map or mod can provide

Everything a map or mod can give Qrusty to draw, in one table. All of it works the same in QuakeSpasm or Ironwail, except the palettes, which only Qrusty reads.

| What | Where it goes | Notes |
|---|---|---|
| Fog | worldspawn `"fog" "density red green blue"`, or the `fog` command or `svc_fog` from QuakeC | colors 0 to 1; a density alone gives gray 0.3; a fade time with `fog` or `svc_fog` |
| Sky fog | worldspawn `"skyfog" "0.5"` | 0 to 1; only with fog on |
| Skybox | worldspawn `"sky" "name"` (also `"skyname"`, `"qlsky"`), the `sky` command or `svc_skybox`; six images `gfx/env/<name>rt`, `bk`, `lf`, `ft`, `up` and `dn`, .png or .tga | square faces up to 1024; PNG needs SDL 3.4 |
| Translucent liquids | worldspawn `"wateralpha"`, `"lavaalpha"`, `"slimealpha"`, `"telealpha"`; a vis that sees through liquids | or a maps/name.vis file for old BSP29 maps |
| Colored light | maps/name.lit (QLIT version 1), in the map's own game folder or a later one | not the BSPX lump |
| Lit water | liquid faces compiled with lightmaps | faces flagged TEX_SPECIAL stay unlit |
| Translucent entity | an `"alpha"` key on the entity, or QuakeC's `.alpha`, 0 to 1 | needs protocol 666 or 999; the weapon takes the player's |
| Cutout surface | a texture name starting with `{`; index 255 is the hole | |
| Cutout model | the MF_HOLEY flag (16384) in the .mdl header; index 255 is the hole | sprites always cut out 255 |
| Entity scale | QuakeC's `.scale` | models and sprites, 1/16 steps up to 15.94 |
| Palette | worldspawn `"palette" "name"`: gfx/name.lmp and gfx/name_colormap.lmp; a mod's gfx/custompalette.lmp and gfx/customcolormap.lmp | Qrusty only |

## The frame, in drawing order

Sections A to M each cover one effect, and most of them are about what gets drawn over what, so here's the order once. The diagram shows where each effect runs: at map load, which reads what the map provides and builds the tables, and in every frame. The letter next to a function is the section that covers it.

```
CL_ParseServerInfo
 |-- Mod_ForName
 |    '-- Mod_LoadBrushModel
 |         |-- Mod_LoadTextures                                 C F I
 |         |-- Mod_LoadLighting                                 B
 |         |-- Mod_LoadFaces                                    E
 |         '-- Mod_CheckWaterVis                                C
 '-- R_NewMap
      |-- Pal_ParseWorldspawn                                   K
      |-- Sky_NewMap                                            A F
      |    '-- R_LoadSkybox                                     F
      |-- Fog_ParseWorldspawn                                   A
      |-- R_ParseWorldspawn                                     C
      '-- R_BuildColorMixLUT                                    C D J

SCR_UpdateScreen
 |-- V_RenderView
 |    '-- R_RenderView
 |         |-- R_SetupFrame
 |         |    '-- R_AnimateLight                              M
 |         |-- R_FogSetupFrame                                  A
 |         |-- R_EdgeDrawing
 |         |    |-- R_RenderWorld
 |         |    |    '-- R_RenderFace
 |         |    |         |-- R_SurfaceInPass                   C D
 |         |    |         '-- R_RecordAlphaFace                 C
 |         |    |-- R_DrawBEntitiesOnList                       D
 |         |    |-- R_EmitSkyBox                                F
 |         |    '-- R_ScanEdges
 |         |         '-- D_DrawSurfaces
 |         |              |-- D_CacheSurface                    M
 |         |              |    '-- R_DrawSurface
 |         |              |         |-- R_DrawSurfaceBlockRGB   B
 |         |              |         '-- R_DrawSurfaceLight      B
 |         |              |-- D_DrawSpans                       E F
 |         |              |-- D_DrawSpansDithered               H
 |         |              |-- D_DrawSkyScans                    F
 |         |              |-- R_FogMarkSky                      A
 |         |              '-- Turbulent                         B G H
 |         |-- R_DrawEntitiesOnList
 |         |    |-- R_DrawSprite                                D E L
 |         |    '-- R_DrawAliasEntity
 |         |         |-- R_SetupEntityTransform                 M
 |         |         |-- R_LightPoint                           B
 |         |         |-- R_SetupAliasTint                       B
 |         |         '-- R_AliasDrawModel
 |         |              |-- R_AliasSetUpTransform             L
 |         |              |-- R_SetupAliasFrame                 M
 |         |              '-- D_PolysetDrawSpan                 H
 |         |                   '-- D_PolysetPlot                B D E
 |         |-- R_EdgeDrawing
 |         |    |-- R_RenderWorld                               C
 |         |    |-- R_DrawBEntitiesOnList                       D
 |         |    '-- R_ScanEdges
 |         |         '-- D_DrawSurfacesAlpha                    C D
 |         |              |-- D_DrawSpans                       A D
 |         |              '-- Turbulent                         A C
 |         |-- R_DrawViewModel                                  D
 |         |-- R_DrawParticles                                  J
 |         |-- R_DrawTranslucentModels                          D
 |         |-- R_DrawViewModel                                  D
 |         |-- R_DrawFog                                        A
 |         '-- D_WarpScreen
 |-- Sbar_Draw                                                  K
 |-- SCR_DrawConsole                                            K
 |-- M_Draw                                                     K
 '-- VID_Update                                                 K
```

`R_RenderView` (r_main.c) draws the view. Up to `D_WarpScreen` everything goes into the world layer; the HUD, console and menus are drawn on layers of their own, which `VID_Update` puts together, each in its own palette. The two `R_EdgeDrawing` calls are the same edge-sorting renderer run twice. The main pass draws what's opaque and leaves what's translucent to the alpha pass, which runs after the opaque models and only when the main pass found something for it. Translucent models, and a translucent weapon, wait until after the alpha pass and the particles. The main pass records the translucent world faces it comes across with their place in the BSP order, so the alpha pass doesn't walk the world again. With `r_threads` the workers draw the same steps in the same order, see [rendering-threads.md](rendering-threads.md).

What ends up over what follows from that order and from what each step does with the z-buffer:

| Step | Draws | z-buffer | Fog |
|---|---|---|---|
| `R_EdgeDrawing`, main pass | the skybox, under everything | not tested, not written | where sky faces cover it, as they're drawn |
| | opaque faces of the world and brush entities, opaque liquids, classic skies; over a skybox, sky faces write only their z, so the box shows there | not tested, the edge sort gives each pixel to the nearest face; written | sky faces as they're drawn, the rest by `R_DrawFog` |
| | cutouts, after the rest of the pass | tested; written where a texel isn't a hole | by `R_DrawFog` |
| `R_DrawEntitiesOnList` | opaque models and sprites | tested and written | by `R_DrawFog` |
| `R_EdgeDrawing`, alpha pass | translucent liquids and brush entities, back to front, blended | tested, not written | what's under each span by its own z, then each texel by its own depth |
| `R_DrawViewModel` | the weapon if it's opaque, nearer than all | tested and written | by `R_DrawFog` |
| `R_DrawParticles` | particles | tested and written | by `R_DrawFog` |
| `R_DrawTranslucentModels` | translucent models, far to near, blended over everything above | tested, not written | by `R_DrawFog`, at the depth behind them; over a translucent surface, which is fogged already, not at all |
| `R_DrawViewModel` | the weapon if it's translucent, blended over everything | tested, not written | like the translucent models |
| `R_DrawFog` | fog over every pixel not fogged yet | read | |
| `D_WarpScreen` | the underwater warp | | `R_DrawFog` comes first, as the z-buffer isn't warped |

## A. Fog

**In GPU ports** fog is a color mixed into every pixel by its distance, smoothly, in millions of colors. QuakeSpasm uses OpenGL's exponential-squared fog with a density of `density / 64`, measured along the view axis, so fog at the edges of the screen is thinner and thickens as you turn toward it. Ironwail measures the real distance from the eye and multiplies the density by 0.85 to make up for it: `1 - exp(-(density * 0.85 / 64 * distance)^2)`.

**In Qrusty** the curve is Ironwail's by default, and QuakeSpasm's with `r_fogdepthcorrection 0` (Graphics → Fog → Distance: Planar). The amount comes in 64 levels. A palette rarely has a color at each level between a wall's color and the fog's, so by default each level of each color is a dither of two palette colors, by an 8x8 Bayer pattern, whose average lies on the way to the fog color. Thick fog looks the same whatever is in it, as in GL. `r_fogdither 0` uses the one nearest color per level instead, with visible steps. How the dithers are planned is in [rendering-color.md](rendering-color.md#g-fog-palette-dither-chains).

**What a map provides.** A worldspawn key, `"fog" "0.05 0.3 0.25 0.2"`: density, then red, green and blue from 0 to 1 (QuakeSpasm's format). A density alone gives a gray of 0.3. QuakeC can change it in play with the `fog` command (stuffcmd) or the `svc_fog` message:

| Command | Does |
|---|---|
| `fog` | prints the usage and the current values |
| `fog <density>` | sets the density, keeps the color |
| `fog <density> <time>` | fades to the density over that many seconds |
| `fog <red> <green> <blue>` | sets the color, keeps the density |
| `fog <density> <red> <green> <blue>` | sets both |
| `fog <density> <red> <green> <blue> <time>` | fades to both; mg1's `trigger_fog` sends its delay this way |

A fade starts from wherever the fog is, even halfway through another fade, as in Ironwail. Worldspawn colors can go past 1; `r_fogbrightness` multiplies them, and the result is clamped to the palette's 0-255. The fog is reset to the worldspawn's when a map or a save loads.

**Settings.** `r_nofog`, `r_fogbrightness`, `r_fogdepthcorrection`, `r_fogdither`, and `r_lockfog` with `r_lockfogd`, `r_lockfogr`, `r_lockfogg` and `r_lockfogb` for your own fog in place of the map's. See [cvars.md](cvars.md#fog).

**How it works.** Most of the view is fogged in one pass after everything is drawn, `R_DrawFog`, which reads each pixel's z, multiplies it by the pixel's cosine to the view axis for distance from the eye, looks the level up in a table indexed by the float's top bits, and the two colors and threshold in `fog_pair`. About 16 instructions a pixel. The tables are rebuilt only when something changes: the color in about 1 ms with the sky's table, the density in 0.05 ms. The sky and translucent surfaces are fogged earlier, as they're drawn, below.

### Sky fog

**In GPU ports** the sky is mixed toward the fog color by `r_skyfog`, the same amount everywhere, whatever its distance: 0.5 by default, 1 to hide the sky in fog completely. It only applies while there's fog.

**In Qrusty** it's the same amount, at one of the 64 levels, but sky pixels don't use the wall dithers. A skybox is dithered already, often from colors far apart, and a dither made for each of its colors would keep bright specks in gray fog and give light skies a pink cast. Each sky color instead gets the two-color dither nearest the fogged color it stands for in that skybox, see [rendering-color.md](rendering-color.md#h-skies-and-skyboxes). At `r_skyfog 1` the sky is all fog color and the skybox isn't drawn at all, which saves its cost.

**What a map provides.** A worldspawn key, `"skyfog" "0.2"`, from 0 to 1. As in Ironwail, `r_skyfog` goes back to its default on every map load and save load, then the map's key applies, until the cvar changes. Mods that set it from QuakeC with stuffcmd, as Arcane Dimensions does, have to send it again after a load.

### Fog over translucent surfaces

Windows and water write no z, so a post pass alone would fog them by whatever is behind them: a near waterfall over a far island would be fogged as far away as the island, and glass over the sky would come out the sky's fog color. GL gets `a * fog(texel) + (1 - a) * fog(behind)`, each part fogged by its own distance. Qrusty does the same: before each translucent span is drawn, `R_FogUnder` fogs what's under it by its own z and marks it as done, and `R_FogTexel` fogs each texel by the span's own depth before it's blended. The sky is fogged as it's drawn for the same reason, so translucent surfaces over the sky blend with fogged sky. Both alpha styles do it, and so do lit and Half-Life water. The result matches Ironwail renders of the same scenes.

### Fog limits and costs

- **Colors the palette can't reach** stay off: a pure red or saturated purple fog is the nearest dither the palette has.
- **Fog color fades** rebuild the color tables every frame the rounded color changes, about 1 ms. Density fades cost almost nothing.
- **Translucent particles in front of a translucent surface** fog what's behind twice. Translucent models and a translucent weapon get the fog of what shows through them, by its depth, which overdoes it for a near model over a far wall, and none over a translucent surface.
- **The void** outside the map is `r_clearcolor`, unfogged, as in Ironwail.
- **Translucent surfaces** cost more with fog: 5% more cycles on a view with a waterfall, 11% where water fills the view.

## B. Colored light and lit water

**In GPU ports** a .lit file gives every lightmap sample a color, the texture is multiplied by it, and models are lit by the colored light under them, per vertex.

**In Qrusty** a surface is lit per texel by WinQuake's colormap three times, once with each channel's light, and the red, green and blue of the three results are matched to the nearest palette color through a 64x64x64 table. The colormap's own curve, overbright included, still decides how light falls off. Models get one tint for the whole model, the light color under it, and their brightness from the colormap as in WinQuake. Fullbright texels (224 and up) keep their color under colored light, and models named in `r_fullbright_list` (projectiles, flames) aren't tinted. The details are in [rendering-color.md](rendering-color.md#e-colored-light-and-the-lit-tables).

Dynamic lights are white, except the 2021 rerelease's blue quad and red pentagram glows. On a map without a .lit file every light is folded back into one channel, colored dynamic lights too.

**What a map provides.** maps/name.lit next to name.bsp, in the format LordHavoc defined and ericw-tools' light writes: "QLIT", version 1, then three bytes per sample. It's used only from the map's own game folder or one that comes later in the search path, so an id1 .lit can't color a mod's map of the same name, and only when its size matches the map's lighting (else "Outdated .lit file"). The BSPX RGBLIGHTING lump inside the BSP isn't read, nor are .lit2 or HDR lighting; Ironwail 0.8.3 reads no BSPX lumps either. Quake 64 maps carry colored light in the BSP and need no .lit.

### Lit water

**In GPU ports** liquids compiled with lightmaps are lit like walls, under the warp (`r_litwater`).

**In Qrusty** a lit texture can't be kept in the surface cache, because the warp moves every texel every frame. A lit liquid's cache block holds only its light, one colormap row per texel (four bytes with a .lit file, one per channel). Each pixel warps the texture, then lights the texel by the row under its unwarped position: one colormap load a pixel, or three and the nearest-color table with a .lit file. The light stays still while the texture moves, as in GL.

**What a map provides.** Liquid faces with lightmap samples, as compilers write for lit water. A liquid face flagged TEX_SPECIAL is unlit, drawn as WinQuake draws water. A face that isn't TEX_SPECIAL but has no samples on a lit-water map is dark, as in QuakeSpasm: ericw-tools' light writes no samples for faces that would be all black.

**Settings** for both: `r_rgblighting`, `r_litwater` and `r_labmixpal`. See [cvars.md](cvars.md#lighting).

### Light limits and costs

- **One light color per model.** A model half in red light and half in blue is one color, the color under its origin.
- **Rounding.** Colors go through a table of 6 bits a channel; with a .lit file even white light changes 9 of id1's 256 colors slightly (see [rendering-color.md](rendering-color.md#limits-and-known-differences)).
- **Building a lit face** takes 7 table loads a texel instead of 1, but only when the surface cache builds it; on screen it costs the same as an unlit face.
- **Lit water** costs a load per pixel, 7 with a .lit file. Large faces get their light at a coarser spacing, since a cache block holds at most 64 KiB.
- **Model light** is interpolated between lightmap samples only on maps with a .lit file, and taken from the nearest sample otherwise, as in WinQuake.

## C. Translucent liquids

**In GPU ports** water, slime, lava and teleporters can be drawn see-through, with the world under them blended in. This only looks right on maps whose vis was compiled to see through liquids; on others, the rooms under the water were never marked visible from above it and show as holes. QuakeSpasm checks the map's vis when it loads and keeps liquids opaque where it wasn't made for it.

**In Qrusty** it's the same check, QuakeSpasm's code by ericw: if any water, slime or lava leaf sees a leaf of other contents, that liquid can be translucent. Translucent liquid faces are left out of the main pass and drawn in the alpha pass, back to front, over everything opaque, the models included. Each pixel mixes the liquid's texel with what's under it through the 2 MiB mixing table (`r_alphastyle 0`, Mix), or draws a share of the liquid's pixels by the 8x8 Bayer pattern (1, Dither), see [rendering-color.md](rendering-color.md#f-translucency-the-mixing-table-or-dither). Lit water, Half-Life water, dithered textures and fog all work on translucent liquids.

**What a map provides.**

- **Vis.** A map compiled so that vis sees through liquids. For older BSP29 maps there are external vis files, maps/name.vis or a game-wide gamedir.vis, read when `external_vis` is on (QuakeSpasm's).
- **Keys.** Worldspawn `"wateralpha"`, `"lavaalpha"`, `"slimealpha"` and `"telealpha"`, from 0 to 1, set the liquids' opacity when the map loads. A map's own key applies even when the check says the map isn't vised for it: that's the author's call.
- **Brush entities.** Liquid types that no world leaf has are assumed vised, so a liquid on a brush entity, such as Arcane Dimensions' func_illusionary teleporters, can be translucent.

**Settings.** `r_wateralpha`, `r_slimealpha`, `r_lavaalpha`, `r_telealpha` and `r_novis`, see [cvars.md](cvars.md#liquids). They default to 1, opaque; 0 for slime, lava or teleporters means "the water's value", and QuakeSpasm and Ironwail default to 0 for those three. On a map not vised for a liquid the cvar is ignored when the map loads, and the Liquids menu says "Not supported by the current map"; setting it during the map still applies it, with the holes. `r_novis 1` ignores the map's vis entirely, which allows translucent liquids anywhere at a cost in speed; it has to be on when the map loads for the liquids to count as vised.

### Liquid limits and costs

- **Liquid textures are 64x64.** Larger and smaller ones are resized to it when the map loads, by nearest texel, and liquids have no mipmaps. GPU ports draw them at their own size.
- **Things under the water show over it.** Particles and translucent models are drawn after the alpha pass, and the water writes no z, so a particle or a translucent model under translucent water, or behind a window, is drawn over it as if it were in front: the particle unblended, the model blended into the water's color. Opaque models are drawn before the water and show through it right. Ironwail draws in the same order, but its order-independent transparency (`r_oit`, on by default) blends them all right in any order.
- **Steps of opacity.** Mix has 32 levels, Dither 64.
- **The mixing table** takes about a tenth of a second to build (109 ms in LAB, 51 ms in RGB with id1's palette). It's built while the map loads when the map has a translucent liquid or entity, or the game's QuakeC has an `alpha` field to make one with, so that's only a mid-game hitch when the alpha is turned down during play.
- **Fog** over translucent liquids, see [Fog](#fog-over-translucent-surfaces).

## D. Translucent entities

**In GPU ports** models, brush entities such as windows and waterfalls, and the weapon can be drawn see-through by their alpha. Ironwail blends them in any order with order-independent transparency. Sprites are the exception: Ironwail, QuakeSpasm (Spiked too) and vkQuake draw them opaque whatever their alpha, with index 255 cut out as in WinQuake. DarkPlaces and FTE blend them, and add them onto the screen when the entity has DarkPlaces' additive flag (`EF_ADDITIVE`, 32).

**In Qrusty** translucency reaches:

- **Brush entities** (func_wall windows and the like), which go to the alpha pass with the liquids and are sorted with them, back to front. Their alpha replaces a liquid's own on their liquid faces. Faces that share a leaf are ordered by their nearest point.
- **Models**, blended per pixel through the mixing table or the stipple. They're drawn after the rest, the alpha pass and the particles included, far to near, and write no z, as in Ironwail.
- **The weapon**, the same way, by the player's own alpha, which the server sends with the player's state (`SU_WEAPONALPHA`), as in Ironwail. A translucent one is drawn last, so it blends over everything else.
- **Particles**, by `r_particlealpha`, see [Particles](#j-particles).

Sprites are drawn opaque whatever their alpha, as in Ironwail and QuakeSpasm, but left out at the lowest step like the rest. Sprite alpha is not planned. The mods that give sprites an alpha, mostly on explosions (Arcane Dimensions 0.85, Quoth 0.6), set DarkPlaces' additive flag with it, so the alpha alone wouldn't give the look they aimed for. The server drops that flag's bit anyway unless the QuakeC is the 2021 rerelease's, which uses it for the pentagram light. On translucent brush entity faces, texels of index 255 are left out as holes, cutout or not.

**What a map or mod provides.** An `"alpha"` key on the entity in the map, from 0 to 1, which works even when the mod's QuakeC has no `.alpha` field, or QuakeC setting `.alpha`. 0 means opaque, the default. The server sends it with protocol 666 or 999, not 15, and Nehahra's protocol extension (`U_TRANS`) is read too. The alpha travels as a byte from 1 to 255 and is read back as (byte - 1) / 254, as in Ironwail. An alpha so small it rounds to the lowest step (about 0.002) or a negative one makes the entity invisible: the server doesn't send it unless it has effects, and then nothing of it is drawn, the weapon included, as in Ironwail. A hidden brush entity doesn't start an alpha pass either.

**Settings.** `r_entalpha` (off draws everything opaque, the weapon and entities at the lowest step included, as the Classic preset does) and `r_alphastyle`. See [cvars.md](cvars.md#textures-and-translucency).

### Entity limits and costs

- **Translucent models are sorted by their origins**, not per pixel. Two that pass through each other are drawn one over the other whole, the one whose origin is nearer on top. They come after translucent liquids, windows and particles, so one under water or behind glass shows over it (see [Translucent liquids](#liquid-limits-and-costs)).
- **No z within a model.** Where a translucent model covers itself, as an arm in front of a body does, Mix blends both layers and Dither shows whichever triangle came later. GPU ports without order-independent transparency blend both layers too.
- **Fog** fogs a translucent model and what shows through it by the depth behind it, see [Fog](#fog-limits-and-costs).
- **Per pixel** a blend is a load of the pixel under it and a load from the table; the stipple is a compare, and runs about 11% faster with everything on screen translucent (demo1 at 1080p, 254 fps against 225).
- **The mixing table** can still be built mid-game, about a tenth of a second, when `r_alphastyle` is switched to Mix, or in a demo or on another's server, where only the QuakeC there knows that something will get an alpha. Once built it lasts until the palette changes.

## E. Cutouts

**In GPU ports** fences, grates and foliage are textures whose name starts with `{`, and palette index 255 in them is a hole: the GPU discards those texels by an alpha test. Models flagged MF_HOLEY get the same treatment for their skins, and sprites always had it.

**In Qrusty** it's the same rule, drawn in a different way. The edge sorter of a software renderer draws, for each span of the screen, only the nearest surface, so a surface with holes can't be allowed to hide what's behind it. Cutout surfaces take part in the edge sort but never hide anything, and after all the opaque surfaces of the main pass are drawn, the cutouts are drawn over them, z-tested, a texel at a time. Only texels that aren't holes are drawn and write their z, so models, particles and fog behind a fence see the fence where it's solid and the room where it isn't.

- **Mipmaps.** Cutouts keep full detail twice as far as other surfaces (`r_cutoutmipscale 2`), so fences don't turn to mush as soon as walls do. Rebuilt mipmaps keep their holes, see [Rebuilt mipmaps](#i-rebuilt-mipmaps).
- **Faces seen from behind** are skipped like any other face. Fence brushes have a face on each side, and the back one couldn't draw a pixel anyway.
- **Models** with MF_HOLEY leave out skin index 255 before the texel is lit, so colored light can neither open nor close their holes. Without the flag, 255 is an ordinary color: over a hundred models in released mods have stray 255 texels where no hole was meant.
- **Sprites** always leave out 255, as in WinQuake.

**What a map provides.** Textures named `{name` with index 255 for the holes. ericw-tools compile fence brushes as solid leaves of their own, which leaves some faces listed only by those leaves or hidden by vis behind them; Qrusty draws them, as [rendering-culling.md](rendering-culling.md#b-what-the-world-walk-skips-and-what-it-must-still-find) explains. Models need the MF_HOLEY bit (16384) in the flags of their header.

### Cutout limits and costs

- **The colormap has to leave 255 alone.** A world cutout's holes are found after lighting, in the surface cache, so a custom colormap that maps 255 to another color in some row closes them, and with a .lit file the nearest-color table has to map 255 to itself. Both hold for id1's palette and colormap; with custom palettes they aren't guaranteed.
- **Cost.** A cutout is drawn over the pixels it covers after they were drawn once, and every pixel is tested. Maps built from tens of thousands of cutout faces, such as peril3.0's forest (80,000 of 191,000 faces), are among the heaviest to draw; [rendering-culling.md](rendering-culling.md#c-cutout-spans) covers what keeps them playable.
- **`r_drawflat`** draws cutouts as whole flat polygons.

## F. Skies and skyboxes

### Classic skies

**In WinQuake** a sky texture is two scrolling 128x128 layers, the front with holes (index 0) over the back, projected as a dome. A map can name several sky textures, but WinQuake keeps one sky, the last loaded, and draws every sky face with it; QuakeSpasm too. Ironwail keeps one per texture.

**In Qrusty** each sky texture has its own, on the world and on brush entities, and the layers are composed into an 8-bit texture as they scroll. At a field of view of 90 with the Classic `r_fovmode`, the projection is WinQuake's own; at other settings each pixel is mapped the same way from its own view direction. Textures that aren't 256x128 are resampled to it. Quake 64 skies blend their front layer half over the back through the mixing table instead of masking it. `r_skysmooth` scrolls the layers by fractions of a texel instead of whole texels.

### Skyboxes

**In GPU ports** a skybox is six true-color images on a cube around the eye.

**In Qrusty** each face is converted to the palette once, when it loads, by error diffusion with guards against the artifacts it gives on real skies (see [rendering-color.md](rendering-color.md#h-skies-and-skyboxes)). It's then an 8-bit texture like any other: the six faces are emitted as surfaces of a cube 128 units around the eye and drawn under the frame, and sky faces of the world and of brush entities write only their z over them, so the box shows where they are. Anything else draws over it, and holes in the map show `r_clearcolor`, as in WinQuake and Ironwail. With `r_dithertex` the box is drawn dithered at any distance.

**What a map provides.**

- **The name.** Worldspawn `"sky" "name"`; the Half-Life and Quake Live keys `"skyname"` and `"qlsky"` work too. QuakeC can change it during the map with `svc_skybox` or the `sky` command, which is how several skyboxes take turns on one map; there's one at a time, and it replaces all the classic skies.
- **The images.** `gfx/env/<name>rt`, `bk`, `lf`, `ft`, `up` and `dn`, each tried as .png first (with SDL 3.4 or newer) and then .tga, as in Ironwail. TGA can be 24 or 32 bits, uncompressed or RLE, or 8 bits with a 24-bit palette. If one face is missing, the skybox isn't used.
- **The size.** Faces are resized by nearest texel to a square of 256, 512 or 1024, the smallest that fits their larger side; larger faces are reduced to 1024.

**Settings.** `r_enableskybox`, `r_skynoise` (how far the dither spreads the error; applies to skyboxes loaded after the change), `r_skysmooth` and `r_skyfog`. See [cvars.md](cvars.md#sky).

### Sky limits and costs

- **Loading** six 1024 faces takes 86 ms on top of decoding them, six 512 faces 21 ms. A palette change converts the skybox again.
- **Drawing.** The box is drawn under the whole view and covered where there's no sky; at full sky fog it's skipped.
- **No JPG, no alpha, no wind.** The alpha channel is ignored. Ironwail's `gfx/env/<name>wind.cfg`, which drifts the sky, isn't read.
- **Colors the palette doesn't have**, such as most sky blues, are dithered from what it has. Flat out-of-gamut blue can keep a light and a dark column at face edges.
- **Memory.** The six faces take 6 MiB, allocated statically.

## G. Half-Life water

**In GPU ports** liquids get Quake's sine warp; QuakeSpasm and Ironwail have nothing like this.

**In Qrusty** `r_hlwater 1` (Graphics → Liquids → Style: HL) replaces the warp with one in the style of Half-Life's water: two crossing cosine waves that shift the texture, and three fixed ripples per 64-texel tile that spread out from their centers and fade within most of a tile. It applies to every liquid, opaque or translucent, lit or not.

**Settings.** `r_hlwaterquality` (High also adds the ripples of the four neighboring tiles, so they cross tile edges instead of being cut off there), `r_hlwavescale` for the waves' size and `r_hlripplescale` for the strength of both. See [cvars.md](cvars.md#liquids).

**How it works.** `D_TurbSample` (d_scan.c) takes each pixel's position in its tile, moves it by `HLWarp` and `HLRipple`, and reads the texel there. Square roots and cosines come from tables. All of it is floating point per pixel, about 25 times the cost of the classic warp per pixel; High quality runs five times as many ripples. The pattern repeats every 64 texels like the texture.

## H. Dithered texture filtering

**In GPU ports** magnified textures are filtered bilinearly: each pixel mixes the four nearest texels, which blurs the pixel look.

**In Qrusty** `r_dithertex 1` (Graphics → Misc → Textures: Dithered) does what Unreal did on CPUs without blending: each pixel reads the texture a fraction of a texel up and to the left, by one of four offsets that depend on its place in a 2x2 block of the screen. Next to each other, the pixels show the texels on either side of every edge, and from a little way off the eye blends them into a gradient, while every pixel is still a texel's own color. The offsets are in [rendering-color.md](rendering-color.md#b-mip-choice-and-dithered-filtering).

It applies to the world and brush entities at full detail only, where it shows; to models, liquids and skyboxes at any distance. On models a dithered sample that would land off the skin's triangles, on the background of the skin, takes the plain texel instead. Sprites and particles aren't dithered.

**Cost.** About 30% more instructions than plain sampling on demo1 at 1080p. The Fancy preset turns it on.

## I. Rebuilt mipmaps

**In GPU ports** the engine makes its own mipmaps from the full-size texture when it loads, and ignores the ones in the BSP.

**In Qrusty**, as in WinQuake, the map compiler's mipmaps are used, unless they're broken. Some compilers average texels into colors the texture doesn't have: a fullbright red that glows on a dark wall in the distance, or index 255 that turns the edges of a cutout pink. Some tools write mipmaps that are all black, and some wad tools stored lumps so that the mipmaps end with the next texture's header. With `r_rebuildmips 2` (Auto, the default) a texture's mipmaps are rebuilt when the map loads if:

- the texture has index 255 (every cutout);
- a mipmap has a fullbright color the full-size texture doesn't have;
- a mipmap is all black under a full-size texture that isn't.

Clobbered mipmaps are rebuilt at any setting. `r_rebuildmips 1` rebuilds every texture, 0 none but the clobbered.

**How it's rebuilt.** erysdren's qremip takes, for each texel of a mipmap, the 2x2 texels of the full-size texture at the top left of the block it stands for. If any of them is 255, the mipmap texel is 255, so holes stay holes. If any is a fullbright color, it's the first of the four, unchanged. Otherwise it's the game palette's nearest color, fullbrights left out, to their bilinear mix at the texel's position, which for whole halvings is the first texel itself. So rebuilt mipmaps keep the full-size texture's own colors, one texel from each 2x2, 4x4 or 8x8 block, with holes a little wider.

**Settings.** `r_rebuildmips`, and `r_mipscale` and `r_cutoutmipscale` for how far away textures switch to lower detail. See [cvars.md](cvars.md#textures-and-translucency).

### Mipmap limits and costs

- **Picked, not averaged.** Rebuilt mipmaps are sharper than averaged ones and shimmer a little more in the distance.
- **The game palette** is used, not a map's own.
- **Liquids** have no mipmaps at all.
- **Cost** is at load only. Of id1's 1,981 textures, none needs rebuilding. In 6,055 maps of a mod collection, 320 textures in 144 maps had all-black mipmaps, most of them tool textures.

## J. Particles

**In WinQuake** particles are squares of one palette color, larger when near, scaled with the width of the view, from a pool of 2048.

**In GPU ports** they're textured quads, round (QuakeSpasm's default) or square (Ironwail's), blended.

**In Qrusty** they're WinQuake's squares by default, centered on their point (see [rendering-parity.md](rendering-parity.md#particles)), with:

- `r_particlestyle 1`: circles of the same size;
- `r_particlesize`: a fixed size in pixels instead of by distance;
- `r_particlescale`: a multiplier on either size;
- `r_particlealpha`: one opacity for all particles, through the mixing table or the stipple.

They're z-tested and write z, so they hide behind walls and fences and get fogged by their own depth. `r_maxparticles` sets the pool size, 512 to 1048576, 2048 by default, and `-particles <n>` sets it at startup. Trails are emitted by time, at most 72 times a second, as in Ironwail, so higher frame rates don't fill the pool with trail particles, and the brightfield effect (`EF_BRIGHTFIELD`) draws each set of particles once. See [cvars.md](cvars.md#particles).

**Limits.** One alpha for all particles; mods can't give particles their own size or opacity. Busy scenes can run out of the default 2048: a scene with 74 gibbed grunts needs about 16,000, which `r_maxparticles 16384` covers.

## K. Custom palettes and layers

**In GPU ports** the palette is gfx/palette.lmp, used to expand the textures to RGB.

**In Qrusty** the palette is the picture: every color is one of 256, so a different palette and colormap give the world a different look and a different light model, and every table above is rebuilt from them. Four can be in play:

- **The game's**: gfx/palette.lmp and gfx/colormap.lmp, or a mod's gfx/custompalette.lmp and gfx/customcolormap.lmp, which Qrusty reads first.
- **A map's**: worldspawn `"palette" "name"` loads gfx/name.lmp and gfx/name_colormap.lmp for that map only. Both files have to be there.
- **The player's**: `worldpal <palette> <colormap>`, names in gfx/ without .lmp, which lasts until a map brings its own and comes back after it. `worldpal palette colormap` loads gfx/palette.lmp and gfx/colormap.lmp again.
- **The UI's**: `uipal <palette>` for the menus and HUD.

The HUD, menus, console and centerprints are drawn on layers of their own (`lyr_` cvars), so that centerprints can stay in the standard palette and readable when a mod darkens the screen. Both are explained in [rendering-color.md](rendering-color.md#a-palettes-and-colormaps) and [its layers section](rendering-color.md#k-four-layers-and-their-palettes); the settings are in [cvars.md](cvars.md#layers-and-palettes).

**Limits.** Rebuilt mipmaps use the game palette, not a map's, and CSQC translucency on the UI layer is mixed for the world palette.

## L. Entity scale

**In GPU ports** the QuakeC field `.scale` makes models and sprites larger or smaller, and in Ironwail brush entities too.

**In Qrusty** models and sprites are scaled: the model's transform, its bounds for culling, and the static entities' place in the world all take the scale. Sprites are drawn where their frame's own origin puts them; WinQuake centered every frame on the entity, which puts a sprite whose origin is at its bottom, such as some mods' flames, half its height too low, scaled or not. id1's sprites are all centered, so they look the same.

**What a mod provides.** `.scale` in QuakeC. The server sends it as a byte in 1/16 steps, from 0.0625 to 15.94; 0 means 1, and values past 15.94 don't fit the byte. Moving entities get it with protocol 666 or 999, static entities and baselines with 999 only, as in Ironwail.

**Limits.** Brush entities aren't scaled: no map in a collection of 9,792 scales one. How it would be done is under [Tried and rejected](#tried-and-rejected).

## M. Interpolation

Smooth animation is borrowed from Mark V (its code goes back to FitzQuake and MH): `r_lerpmodels` blends a model's vertices between animation frames, and `r_lerpmove` smooths monsters and objects that move in steps. Models in `r_nolerp_list` (flames, torches) aren't blended with `r_lerpmodels 1`. Both are off by default, for WinQuake's look, and on in the Fancy preset; QuakeSpasm and Ironwail have them on. The weapon blends over the time the server says its next frame comes.

Two more come from the GPU ports: `v_gunkick 2` (QuakeSpasm's) smooths the weapon's recoil, and `r_lerplightstyles` (Ironwail's) smooths light animations. In a software renderer a light change rebuilds every face it touches in the surface cache, so a face is kept while its light is within one colormap shade of what it was built with, at its brightest sample. See [cvars.md](cvars.md#interpolation).

## Tried and rejected

- **Skybox wind.** Ironwail's `gfx/env/<name>wind.cfg` drifts two copies of the sky across the box; 25 maps in 9 mods use it. Here the box is six polygons through the ordinary span drawer, and a drift in direction space bends across faces, so it would need a span path of its own that reads the box per pixel. Dropped.
- **Brush entity scale**, skipped because nothing uses it. It would divide the eye's position in the entity's space by the scale, and put 1/scale on the 1/z planes, the texture gradients, the clipping plane distances and the bounds.
- **Cutting out index 255 on every model** makes pinholes in about a hundred models that never meant them, so the MF_HOLEY flag decides, as everywhere else.
- **Fogging skyboxes in RGB** (keeping the true-color faces and converting after fog): declined for the memory and the hitch of converting again on every fog change. The fog and dither choices that were rejected are in [rendering-color.md](rendering-color.md#tried-and-rejected).
