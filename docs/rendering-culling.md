# Culling

How Qrusty Quake skips the parts of a frame that can't be seen before the software renderer spends time on them: hidden level geometry, models behind walls, brush entities behind walls, back-facing and sub-pixel faces, and the extra cost of cutouts. Written for engine programmers.

This is the fourth of five rendering documents. [rendering-parity.md](rendering-parity.md) covers matching WINQUAKE.EXE's pixels, [rendering-color.md](rendering-color.md) the palette, colormap, fog and blending, [rendering-features.md](rendering-features.md) the modern effects, and [rendering-threads.md](rendering-threads.md) the worker threads, including how the culling described here runs next to them. Cvar names, defaults and menu paths are in [cvars.md](cvars.md).

The test demos that this document refers to are available for download in v1.0.3's GitHub release.

## Contents

- [Summary](#summary)
- [Why modern maps need it](#why-modern-maps-need-it)
- [WinQuake, GPU ports and Qrusty](#winquake-gpu-ports-and-qrusty)
- [Settings](#settings)
- [The frame, in culling order](#the-frame-in-culling-order)
- [A. World coarse occlusion](#a-world-coarse-occlusion)
- [B. What the world walk skips and what it must still find](#b-what-the-world-walk-skips-and-what-it-must-still-find)
- [C. Cutout spans](#c-cutout-spans)
- [D. Models: the z-buffer test](#d-models-the-z-buffer-test)
- [E. Brush entities](#e-brush-entities)
- [Why Auto means "not BSP29"](#why-auto-means-not-bsp29)
- [The rule: culling never changes the picture](#the-rule-culling-never-changes-the-picture)
- [How it was verified](#how-it-was-verified)
- [Speed on the test maps](#speed-on-the-test-maps)
- [Limits and known differences](#limits-and-known-differences)
- [Tried and rejected](#tried-and-rejected)

## Summary

WinQuake's renderer never draws a pixel twice: its edge list sorts every surface in view and draws only the nearest one at each pixel. That makes hidden surfaces free for the rasterizer and expensive for the front end, because every surface that enters the edge list is clipped, projected, sorted and stepped down the screen whether it ends up visible or not. On id's maps the PVS keeps that list short. On modern maps it doesn't: vis compiled around thousands of detail brushes lets nearly the whole map through, and a frame starts with tens of thousands of faces.

Qrusty removes hidden work in layers, each placed where the information to prove a thing hidden first exists:

- **World faces and BSP subtrees** are tested against a coverage map of 8x8-pixel tiles that the faces already drawn have filled. The BSP walk goes front to back, so whatever filled a tile is in front of everything that comes later, and the tiles need no depth.
- **Models** are tested against the finished z-buffer of the world, the same buffer their pixels would be tested against.
- **Brush entities** are tested against the tiles with depth, which for them gives the same answer as the edge list's key order; in the alpha pass it is the z-test itself.
- **Faces that can't draw a pixel** are dropped by rule: world cutouts seen from behind, faces between pixel centers, and the parts of brush entities in BSP leaves the walk never entered.
- **Cutouts** are drawn as one whole span per scanline, collected in a single pass over the edges, and their edges stay out of the sorted edge list.

The rule for all of it is that culling never changes which surface shows at a pixel; every margin errs toward drawing. The three culling cvars default to Auto, which turns them on only for maps in a format other than id's original BSP29, because on vanilla maps they cost more than they save.

## Why modern maps need it

**The edge list pays per surface, not per pixel.** For every face that reaches `R_RenderFace` (r_draw.c), WinQuake clips each edge against the view frustum, projects it, inserts it into the list of the scanline it starts on, and then, on every scanline the face covers, steps the edge, keeps the active edge list sorted, and pushes and pops the surface on the surface stack at each crossing (`R_ScanEdges`, `R_GenerateSpans`, r_edge.c). None of that depends on whether the face is visible. A GPU renderer pays for a hidden triangle with a little vertex work and an early depth rejection per pixel, in parallel; the edge list pays the full front-end price in serial code.

**Vis is weak on modern maps.** `vis` computes leaf-to-leaf visibility from the structural brushes only. Modern maps build most of their detail from `func_detail`, `func_wall` and `func_illusionary`, which vis doesn't see. qbj3_radiatoryang's source has about 480 structural brushes against about 7,200 detail and entity brushes. On it and on alk_corrupt (alk1.2), the PVS of a random leaf takes in about 96% of the world's faces. Tershibboleth builds its towns from brush entities, which vis ignores, so shib8's PVS sees the whole city through its Colosseum.

**A perfect PVS wouldn't fix it.** To find out how much better vis could ever do, a test build recorded per view leaf every leaf and every face that actually got a pixel over a demo, and ran the demo again with that as the PVS. It saved 3-16% of the renderer's time on one thread (see [Tried and rejected](#tried-and-rejected)). Most faces that are hidden are hidden from where the player stands, not from the whole leaf, and only a test made each frame can drop them.

**The counts.** Per frame at 640x480:

| Map | In the BSP | Per frame |
|---|---|---|
| The Immortal Lock, testdemo3 | 1.7M faces, 1.2M nodes | about 105,000 node visits; 37,000 faces reached, 26,700 put in the edge list, 9,500 of them drawn |
| peril3.0 country, scene1 | 191,000 world faces, 80,000 of them cutouts | 56,000 surfaces would enter the edge list without the cutout rules below, 20,000 of them cutouts seen from behind |
| Tershibboleth shib7, testdemo2 | 852 func_illusionary with 114,000 cutout faces | 30,000 surfaces, 17,700 of them cutouts |
| qbj3_radiatoryang, testdemo1 | 114,000 world faces | 6,300 faces tested, 2,700 put in the edge list, about 950 drawn |

On The Immortal Lock the PVS rejects 17,800 node visits a frame, the frustum about 1,000, coarse occlusion 1,400. Three quarters of the faces the walk reaches draw nothing, and so do two thirds of those that enter the edge list.

## WinQuake, GPU ports and Qrusty

| | WINQUAKE.EXE | QuakeSpasm | Ironwail | Qrusty |
|---|---|---|---|---|
| World visibility | PVS, then the BSP walk tests node boxes against the frustum and skips faces seen from behind | PVS leaves tested by their boxes against the frustum, then each face by its box and side (`R_MarkSurfaces`) | the same tests per face, in a compute shader (`cull_mark_compute_shader`, gl_shaders.h) | WinQuake's walk, plus coverage tests of nodes and faces, and sub-pixel faces |
| Hidden surfaces | the edge list: each pixel drawn once, every surface in view sorted | the GPU's depth buffer | the GPU's depth buffer | the edge list, with most hidden surfaces removed before they enter it |
| Models | frustum only (`R_AliasCheckBBox`) | frustum only (`R_CullModelForEntity`) | frustum only | frustum, then the z-buffer under the model's screen rectangle |
| Brush entities | frustum, then clipped into the PVS leaves of the world | frustum only | frustum only | frustum, a box test against the tiles, the model's own face tree, faces tested one by one, clipped into the leaves the walk entered |
| Occlusion culling | none | none | none | the three culling cvars, on by default for non-BSP29 maps |

GPU ports don't need occlusion culling: the depth buffer rejects hidden fragments at little cost, and the faces go to the GPU in batches. The rest of this document is about a renderer where every hidden face costs what a visible one does until it's culled.

## Settings

| Cvar | Menu | What it culls |
|---|---|---|
| `r_coarseocclusion` | Graphics → Performance → World Culling | world faces and BSP subtrees behind world faces, and world faces smaller than a pixel |
| `r_entocclusion` | Graphics → Performance → Model Culling | alias models behind the world, brush entities and models drawn before them |
| `r_bmodelocclusion` | Graphics → Performance → Brush Culling | brush entities, their face-tree nodes and their faces, behind world faces and nearer brush faces; only while World Culling is active |

Each takes 0 Off, 1 On, 2 Auto (the default): on when the world model's `bspversion` isn't 29, which counts BSP2, 2PSB and Quake 64 maps (`R_OcclusionModeOn`, r_coarse.c). `r_showtris` turns all three off while it's on, and `r_draworder` turns brush culling off. `r_speeds` prints a "Coarse rejected" line while World Culling is active, a "Brush entities occluded" line while Brush Culling is, and an "Entities occluded" line while Model Culling is; the last stays at 0 with `r_threads` on, see [Models](#d-models-the-z-buffer-test).

The skips that can't change anything at all, such as world cutouts seen from behind and brush faces in leaves the walk never entered, have no cvar and apply to every map.

## The frame, in culling order

Culling happens at a handful of points in a frame, and each one can only use what the stages before it have built. Sections A to E describe them. The diagram shows where each one runs, at map load and in the frame: the letter next to a function is the section that covers it.

```
CL_ParseServerInfo
 '-- Mod_ForName
      |-- Mod_LoadBrushModel
      |    |-- Mod_RelistFaces                                      B
      |    |-- Mod_FindVisOrphans                                   B
      |    '-- Mod_SetupFaceTree                                    E
      '-- Mod_LoadAliasModel
           '-- Mod_CalcAliasBounds                                  D

R_RenderView
 |-- R_MarkLeaves                                                   B
 |    '-- R_SeeThroughOrphans                                       B
 |-- R_CoarseOcclusionBeginFrame                                    A
 |-- R_EdgeDrawing
 |    |-- R_RenderWorld
 |    |    '-- R_RecursiveWorldNode                                 B E
 |    |         |-- R_CoarseOcclusionTestNode                       A
 |    |         '-- R_RenderFace
 |    |              |-- R_RecordAlphaFace                          A
 |    |              |-- R_CoarseOcclusionTestSurface               A
 |    |              |-- R_EmitFace
 |    |              '-- R_CoarseOcclusionAddSurface                A
 |    |-- R_DrawBEntitiesOnList
 |    |    |-- R_FindCrossings                                      E
 |    |    '-- R_DrawBrushEntity                                    E
 |    |         |-- R_CoarseOcclusionTestBox                        E
 |    |         '-- R_DrawBmodelPolygons                            E
 |    |              '-- R_BmodelFaceNode                           E
 |    |                   |-- R_BoxWorldNode                        E
 |    |                   |-- R_ClipBmodelFace                      C E
 |    |                   |    |-- R_CoarseOcclusionTestBmodelFace  E
 |    |                   |    '-- R_RecursiveClipBPoly             E
 |    |                   '-- R_UnclippedBmodelFace                 E
 |    '-- R_ScanEdges
 |         |-- R_SpanBuffer                                         C
 |         |-- R_SplitCutEdges                                      C
 |         |-- R_NextCross                                          E
 |         |-- R_EmitCutSpans                                       C
 |         '-- D_DrawSurfaces
 |-- R_DrawEntitiesOnList
 |    '-- R_DrawAliasEntity
 |         '-- R_AliasOccluded                                      D
 |-- R_EdgeDrawing
 |    |-- R_RenderWorld                                             A
 |    |-- R_DrawBEntitiesOnList                                     E
 |    '-- R_ScanEdges
 '-- R_DrawTranslucentModels
      '-- R_DrawAliasEntity
           '-- R_AliasOccluded                                      D
```

The functions under `CL_ParseServerInfo` run once, when the map and the models it uses are loaded; `R_RenderView` (r_main.c) runs every frame.

What each stage does, when it runs, and what it leaves for the ones after it:

| Stage | When | Code | What it does | What it leaves for later |
|---|---|---|---|---|
| **Relisted faces** ([B](#b-what-the-world-walk-skips-and-what-it-must-still-find)) | map load, world model | `Mod_RelistFaces` (model.c) | clips each face a leaf lists down the world tree and finds the solid leaves it reaches that don't list it | those faces added to the solid leaves' face lists, which the world walk marks like any other |
| **Vis orphans** ([B](#b-what-the-world-walk-skips-and-what-it-must-still-find)) | map load, world model | `Mod_FindVisOrphans` (model.c) | finds fence leaves that are in no other leaf's PVS, and pairs of leaves that see into the same fence leaf from opposite sides while the first one's PVS lacks the second | `visorphans`, each with a leaf next to it, and `vislinks`, which `R_SeeThroughOrphans` adds to the PVS |
| **Face trees** ([E](#e-brush-entities)) | map load, each brush model | `Mod_SetupFaceTree` (model.c) | checks that every face of the model sits on exactly one node of the model's own BSP tree, and bounds the faces on and below each node | `facetree` and `facebounds`, with which `R_BmodelFaceNode` finds the faces through the tree and tests its nodes |
| **Pose bounds** ([D](#d-models-the-z-buffer-test)) | model load, each alias model | `Mod_CalcAliasBounds` (model.c) | bounds every vertex of every pose three ways: unrotated, yawed, and pitched or rolled | `mins`, `ymins` and `rmins` with their maxima, of which `R_AliasScreenBounds` projects the one that fits the entity's angles |
| **PVS** ([B](#b-what-the-world-walk-skips-and-what-it-must-still-find)) | start of every frame, but redone only when the view leaf has changed | `R_MarkLeaves`, `R_SeeThroughOrphans` (r_main.c) | takes the view leaf's PVS row, adds the vis orphans and links, and stamps every leaf in it and every node above those leaves | `visframe` on those leaves and nodes; the world walk goes into nothing without it |
| **Tile setup** ([A](#a-world-coarse-occlusion)) | every frame, before the main pass | `R_CoarseOcclusionBeginFrame` (r_coarse.c) | decides which of the three culling cvars apply to this map and frame ([Settings](#settings)), sizes the tiles to the view and clears them | `r_coarse_active`, `r_bmodel_occ_active` and `r_ent_occ_active`, which every later test checks; an empty world layer, with the pixels of edge tiles outside the view counted as covered; the brush layer marked unused, so its first fill clears it |
| **World walk** ([A](#a-world-coarse-occlusion), [B](#b-what-the-world-walk-skips-and-what-it-must-still-find)) | main pass, first | `R_RenderWorld`, `R_RecursiveWorldNode` (r_bsp.c) | goes down the BSP front to back, skipping nodes and leaves outside the PVS or the frustum and nodes behind FULL tiles; marks the faces of each leaf it enters, and hands each node's front-facing faces to `R_RenderFace` between the node's two sides | a `keypass` stamp on every node and leaf it went into and a `key` on each non-solid leaf and each node, which brush entities read; the translucent world faces, recorded with keys of their own for the alpha pass (`R_RecordAlphaFace`) |
| **World faces into the tiles** ([A](#a-world-coarse-occlusion)) | main pass, during the walk, at each world face | `R_RenderFace` (r_draw.c); `R_CoarseOcclusionTestSurface`, `R_CoarseOcclusionAddSurface` (r_coarse.c) | drops the face if the tiles hide it or it falls between pixel centers; otherwise puts it in the edge list (`R_EmitFace`) and, if it's opaque and not sky, marks its pixels | the world layer: per tile, the pixels covered, the FULL bit and the farthest 1/z of the faces that covered them; the rest of the walk reads the FULL bits, brush entities and the alpha pass read all three |
| **Brush entities** ([C](#c-cutout-spans), [E](#e-brush-entities)) | main pass, after the walk | `R_DrawBEntitiesOnList`, `R_DrawBrushEntity`, `R_DrawBmodelPolygons` (r_main.c); `R_BmodelFaceNode`, `R_ClipBmodelFace`, `R_UnclippedBmodelFace` (r_bsp.c) | finds the entities whose boxes overlap (`R_FindCrossings`); for entities with alpha 1, tests the entity, its face-tree nodes and its faces against both layers with depth, drops what lies in leaves the walk didn't enter, and clips the faces into the leaves it did; cutout faces go in whole | the brush layer: per tile, the pixels and farthest 1/z of the opaque brush faces that went into the edge list, which the brush faces after them in the pass and the alpha pass read; the rows where faces may cross (`r_crossrow`) and the faces that may (`surf_t.cross`), for the scan |
| **Edge scan** ([C](#c-cutout-spans)) | main pass, last, once the world, the brush entities and the skybox are in the edge list | `R_ScanEdges` (r_edge.c), `D_DrawSurfaces` (d_edge.c) | steps the edges down the screen and gives each pixel to the surface in front, on the marked rows also where two brush faces cross between edges; keeps cutout and skybox edges out of the sort and finds their spans in one pass; draws the spans, cutouts last | the z-buffer, written by every opaque face and by each cutout texel that isn't a hole, which the models are tested against |
| **Models** ([D](#d-models-the-z-buffer-test)) | after the main pass; translucent ones after the alpha pass and the particles | `R_DrawEntitiesOnList`, `R_DrawTranslucentModels`, `R_DrawAliasEntity` (r_main.c); `R_AliasOccluded` (r_alias.c) | skips a model when the z-buffer under its screen rectangle is nearer everywhere than the nearest point it can have; draws the rest | the opaque ones' z in the z-buffer, so an opaque model drawn earlier can hide one drawn later, and the alpha pass is tested against them; translucent ones write none |
| **Alpha pass** ([A](#a-world-coarse-occlusion), [E](#e-brush-entities)) | after the opaque models, only when the main pass found translucent surfaces | the second `R_EdgeDrawing` (r_main.c) | replays the recorded world faces with their keys instead of walking the BSP; tests them, and the brush entities that have translucent faces, against both layers with depth, using the stamps and keys of the main walk | nothing: its faces fill no tiles and write no z |

With `r_threads`, parts of this run on worker threads in the same order, and the model test moves to the workers, see [rendering-threads.md](rendering-threads.md).

## A. World coarse occlusion

`r_coarseocclusion`, r_coarse.c, called from r_bsp.c and r_draw.c.

### Tiles

The view is cut into 8x8-pixel tiles (`COARSE_OCCLUSION_TILE_SIZE`). Each tile has:

- a 64-bit mask of the pixels opaque world faces have covered so far (`r_coarse_occ_pixels`, bit `(y & 7) * 8 + (x & 7)`);
- a FULL bit, set once all 64 are covered, kept in rows of 64-bit words so a run of tiles is checked with a few word operations (`r_coarse_occlusion_bits`, `R_CoarseOccRunFull`);
- the lowest 1/z, the farthest depth, of the faces that covered its pixels (`r_coarse_occlusion_zi`), for the tests that need depth.

Pixels of the last tile row and column that lie outside the view count as covered, so edge tiles can become FULL (`R_CoarseOccClearPixels`). A tile becomes FULL from any number of faces, so a seam between two walls doesn't keep it open, as it would if one face had to cover the whole tile.

### Why the front-to-back walk makes them sound

`R_RecursiveWorldNode` visits the BSP front to back: at each node it goes down the side the viewer is on, emits the node's faces, then goes down the other side. For any line of sight, the cells it crosses are entered in the order it crosses them. Each world face takes a key higher than everything emitted before it, and the edge scanner shows the surface with the lowest key at each pixel. So when a world face comes up for a test, every pixel already marked belongs to a face the scanner will show over it, whatever their depths.

That's why the tiles need no depth for world faces: a FULL tile is a promise that anything the walk reaches later is hidden there. It also means the order of the fills matters, and that only things that come in BSP order can use the promise. Models and brush entities come after the walk and in no depth order, which is why they get the other two tests.

Three conditions keep the promise:

- **Only what's really drawn fills.** Only opaque world faces fill (`R_CoarseOccluderEligible`): not sky, skybox, cutout or translucent faces, and not a face of a liquid with alpha below 1. A face fills only after `R_EmitFace` put it in the edge list.
- **The fill draws like the edge list.** `R_CoarseOccPolyFill` rasterizes the projected polygon with the edge list's own rule (rows and columns from ceil(start) to ceil(end) - 1, left and top inclusive) and a 0.01-pixel margin (`COARSE_OCCLUSION_MARGIN`) toward marking fewer pixels.
- **Nothing near the eye.** A face with any vertex within `NEAR_CLIP` (0.01 units) of the eye plane is neither tested nor filled (`R_CoarseOcclusionBuildPolygon`); the edge list's own near clipping stays in charge of those. Faces with more than 128 edges are skipped the same way.

### Node tests

Before going into an internal node, the walk projects the node's bounding box and asks whether every tile it touches is FULL (`R_CoarseOcclusionTestNode`, `R_CoarseOccBoxCovered`). If so, the whole subtree is skipped: its leaves aren't marked, the pieces of brush entities in it are dropped, and its faces aren't reached. The test is cheap where it fails, which is most of the time: the tile under the box's center is checked first, then four points of a cross-section through the center at the box's smallest half extent, and only then the eight corners. 47-69% of box tests stop at the center and 3-7% cull.

Leaves aren't tested. A hidden leaf would only save marking its faces, each of which is tested anyway, and on The Immortal Lock the 32,000 leaves in view a frame cost more in box tests than they saved. BSP node boxes also bound empty space, so they are rarely wholly covered; most culling happens at faces.

### Face tests and fills

`R_RenderFace` tests each world face that's in the pass (`R_CoarseOcclusionTestSurface`) and, if it goes into the edge list, fills it (`R_CoarseOcclusionAddSurface`). The polygon is built once, by the test, and kept for the fill; with workers, a job builds it ahead of the walk ([rendering-threads.md](rendering-threads.md)).

The test (`R_CoarseOccPolyCovered`) checks the tile under the first vertex first, the common way out for a visible face. If the polygon, margins included, fits in one row of tiles, the run from its leftmost to its rightmost vertex is the answer. Otherwise each edge is clipped against each tile row it crosses, which gives the polygon's exact extent in that row, since a convex polygon is one run per row, and each run is checked with `R_CoarseOccRunFull`. A polygon that touches no tile is never called hidden.

The fill (`R_CoarseOccPolyFill`) finds the polygon's left and right ends on each pixel row, ORs each row's pixels into one word per tile column (`R_CoarseOccRowMask`), and after the last row of a tile row updates each tile it reached once (`R_CoarseOccTileFill`): new pixels, the FULL bit, and the face's lowest 1/z over the tile, taken from the corners of the tile, since 1/z is linear across the screen, and never below the 1/z of the face's farthest vertex.

### Sub-pixel faces

The edge list draws pixel rows from ceil(top) to ceil(bottom) - 1, and columns the same way, so a face that has no whole coordinate between its ends either way draws nothing. When the coarse test builds the polygon of a face that is wholly on screen, it checks that with the same margin, and the main pass drops world faces like that. Far foliage on peril3.0's forest map is 11,000-16,000 such faces a frame. This only runs where World Culling does.

### The alpha pass

The alpha pass draws translucent surfaces over the finished frame, each pixel tested against the z-buffer. By then the tiles are full of what's behind the translucent faces as well as what's in front, so coverage alone says nothing: every test in the alpha pass uses depth, the test the z-buffer would apply, and the occluders' 1/z has to be 1% higher than that of the face's nearest point (`COARSE_OCCLUSION_ZI_MARGIN`). The alpha pass doesn't walk the BSP again: `R_RenderWorld` replays the world faces the main pass recorded (`R_RecordAlphaFace`, r_bsp.c), in BSP order with their keys, and the node and leaf keys the main pass left stay valid for brush entities.

## B. What the world walk skips and what it must still find

**Faces seen from behind.** As in WinQuake, the walk emits a node's faces only when they face the viewer (`SURF_PLANEBACK` against the side, with `BACKFACE_EPSILON`). That includes world cutouts, which WinQuake didn't have: fence brushes have a face on each side, and seen from behind a face's edges come out in the wrong order, so the cutout span code drops the span (its trailing edge is left of its leading edge) and the face never draws a pixel, while costing what any face costs. On peril3.0's forest that's 20,000 of 56,000 surfaces a frame. Brush entity faces are skipped from behind the same way (`R_BmodelFaceFront`).

**Cutouts without a leaf.** World cutouts that face the viewer are emitted from every node the walk reaches, whether or not a leaf marked them, since a cutout can face the viewer while no marked leaf lists it.

**Faces only solid leaves list.** WinQuake's walk returns at solid leaves without marking anything, which was harmless while qbsp wrote every solid leaf as leaf 0. ericw-tools' fence and detail leaves can be the only leaves that list a floor or wall: the strip of floor under a thin decal or fence brush then goes missing, and the void shows through. So solid leaves that pass the walk's tests mark their faces, and then return before efrags and keys, as QuakeSpasm's `R_MarkSurfaces` does. 252 of 6,881 maps checked have such faces. Leaf 0 is never in a PVS row, so vanilla maps don't change.

**Faces listed far from where they are.** Some compilers leave faces out of the solid leaves they sit in and list them in a leaf elsewhere in the room, so a wall would be drawn only while that other leaf is on screen: a wall seen through a grate vanishes, and comes back when the player backs away or looks up. At load, `Mod_RelistFaces` (model.c) clips each listed face down the tree and adds it to the non-zero solid leaves it reaches that don't list it. It adds 175-680 entries on the sewerjam3 and qbj3 maps checked, 0 to 2 on the benchmark maps.

**Fence leaves no PVS has.** Some fence leaves are in no other leaf's PVS. A grate brush 8 units thick can be the only leaf that lists the strips of wall within its thickness, so seen at a grazing angle the void shows through the grate where those strips should be. Vis can also keep the spaces on either side of a grate apart: a lava pit under a floor grate that isn't in the arena's PVS shows as void through the grate. `Mod_FindVisOrphans` (model.c) finds such leaves at load, and `R_SeeThroughOrphans` (r_main.c) adds them, and the far side's PVS through links, when a leaf next to them is in the PVS. Maps without such leaves pay nothing per frame.

Marking from solid leaves and relisting bring Qrusty to what GL engines draw from the same data, since those mark every face of every leaf in the PVS and test each face by its own box. The vis-orphan rule draws more than they do: Ironwail with `r_novis 0` shows the same void through such grates.

## C. Cutout spans

A cutout can't hide what's behind it in the edge sort, so cutout and skybox surfaces never enter the surface stack (`SURF_CUTMASK`, `R_IsCutSurf`, r_edge.c). Each gets one span per scanline, from its rightmost leading edge to its leftmost trailing edge; cutouts are then drawn over the opaque frame, z-tested a texel at a time ([rendering-features.md](rendering-features.md#e-cutouts)). Overdraw there is intended; what has to be cheap is finding the span.

- **Bounds in one pass.** The scanline's single edge walk keeps the bounds per surface (`cutspan_t`, `R_CutLeading`, `R_CutTrailing`) and emits one span per surface at the end (`R_EmitCutSpans`), skipping inverted ones. That's up to 20 times faster than rescanning the active edge list at every cutout leading edge on cutout-heavy synthetic scenes, and the same without cutouts.
- **Edges out of the sort.** Edges that only cutout or skybox surfaces use go into an unsorted array when their scanline comes up, are stepped there and dropped by swapping in the last one (`cutedge_t`, `R_SplitCutEdges`, `R_CutEdges`). The order of the other edges among themselves doesn't depend on them and the bounds are order-free, so the spans come out the same. peril3.0 scene1 and scene3 +6% on one thread.
- **Room for the spans.** The span buffer flushes when it may not hold another scanline: one span per pixel plus one per cutout or skybox surface. With 17,700 cutout surfaces a frame on Tershibboleth testdemo2, a fixed buffer would flush on every scanline, so it grows to fit (`R_SpanBuffer`): 2.6 times the frame rate there.
- **Brush cutouts drawn whole.** In the main pass a cutout face of a brush entity goes into the edge list whole instead of clipped into one piece per world leaf (`R_ClipBmodelFace`, r_bsp.c). The pieces clipping throws away would be hidden by the z-test anyway, and cutouts don't use the pieces' keys. Tershibboleth testdemo2 +38%. The alpha pass still clips them, since it sorts translucent faces by those keys. This changes the picture a little, and toward GL engines: a face picks one mip level instead of one per piece, and pieces lying exactly on a world plane above solid, which clipping drops, show (about 7 pixels a frame on testdemo2).

## D. Models: the z-buffer test

`r_entocclusion`, `R_AliasOccluded` and `R_ZBufferRectBehind`, r_alias.c. Models are drawn after the world and brush entities are in the z-buffer, and the alias rasterizer draws a pixel only where its 1/z is at least the stored one. So if every z-buffer value under the model is strictly nearer than the nearest point the model can have, nothing would be drawn, and the lighting, transform and triangle setup can be skipped.

- **Bounds.** The model's bounds over every vertex of every pose (`Mod_CalcAliasBounds`, model.c), so they hold for interpolated frames and frame groups; a cylinder's box for yawed models and a sphere's box for pitched or rolled ones, scaled by the entity's `scale`.
- **Rectangle and depth.** The eight corners are projected (`R_AliasScreenBounds`); the rectangle is padded by 2 pixels and clipped to the view, and the nearest depth is raised by 6.25% plus 2 units of 1/z * 0x8000. A corner within `ALIAS_Z_CLIP_PLANE` (5 units) of the eye plane, or an absurd projection, means no test. Both margins only ever refuse a cull.
- **The scan.** `R_ZBufferRectBehind` takes the minimum of each run of up to 64 values in a row and stops at the first run holding a value that isn't nearer.
- **State.** A culled model still advances its animation lerp (`R_AliasSyncLerpState`), so it doesn't blend from a stale pose when it comes back into view.

Opaque models drawn earlier in the frame are in the z-buffer too, so a model can hide one drawn after it, and so are the particles by the time the translucent models are drawn. Translucent models are tested like any other: they z-test the same way, they just write no z. Sprites and particles aren't tested.

With `r_threads` on, the test moves to the workers: each band tests the part of the rectangle inside it when it gets to the model's draw command, against what its z-buffer holds at that point (`D_AliasCmd`, d_polyse.c). The main thread still lights and transforms the model, and the "Entities occluded" count of `r_speeds` stays at 0.

## E. Brush entities

`r_bmodelocclusion`, r_main.c, r_bsp.c and r_coarse.c. Brush entities are where modern maps put their detail: Tershibboleth's Colosseum is one `func_wall` of 165,000 faces, alk_corrupt draws 13 translucent `func_illusionary` models of 484-924 faces most of the time.

### How the edge list orders them

A brush entity is clipped into the world BSP (`R_RecursiveClipBPoly`), and each piece goes into the edge list with the key of the world leaf it ended in, or, in the main pass, the key of the node whose plane it lies in. An entity wholly inside one leaf goes in unclipped with that leaf's key. Pieces with the same key are ordered by 1/z at their leading edges (`R_BmodelSurfInFront`, r_edge.c), and the order holds until one of them ends. For two faces that don't pass through each other that is the right order all along: where both cover the screen, the same one is in front. For faces that do, see [Faces that cross](#faces-that-cross). Since the world walk is front to back, along any line of sight the leaves come in depth order, so a world face nearer than a piece always has the lower key, and a world face behind it the higher one.

### Faces that cross

Where one brush entity is sunk into another, a button set into a round pedestal or a door that slides into an arch, faces of the two pass through each other. On a scanline their 1/z lines then cross between edges, and whichever face came in front at its leading edge stays in front up to the next edge. The seam follows the edges of the faces instead of the line where they meet, and a curved entity gets stairs along it. A z-buffered renderer has no such problem.

The scan finds the crossing itself. When the top surface of the stack may cross another surface with its key, `R_NextCross` (r_edge.c) works out from the two planes the first pixel where the other's 1/z is higher, and from the edge at that position on (`scan_t.xlim`, `xc`) `R_KeyFront` puts the nearest one on top: one span ends there and the other's starts. The same happens where the top surface ends and the one below takes over, since the order below the top comes from leading edges that a crossing may have passed. A face counts as in front only where it is nearer by more than 1/65536 of its 1/z (`CROSS_EPS`), so coplanar faces keep their order. Every span is still at least a pixel wide, so the span buffer's bound of one span per pixel holds.

Most frames have no such faces, and the work is limited to where a crossing can be:

- **Which entities.** A crossing is a point inside both entities' bounding boxes. Each main pass, `R_FindCrossings` (r_main.c) sorts the visible brush entities along x and finds the pairs whose boxes overlap with some volume. Boxes that only touch don't count (door segments side by side, an item on a lift), and neither do two entities of the same model in the same place. The faces of the entities in such pairs get `surf_t.cross`.
- **Which rows.** The box a pair overlaps in is projected onto the screen, and its rows, with one more above and below, are marked in `r_crossrow`; a box that reaches the eye plane marks every row. Only marked rows are scanned by `R_GenerateSpansCross`. The rest go through the same code as before.
- **Which faces.** Faces of one entity don't cross: the compiler cut them against each other, so they only meet along edges. Only faces of two different entities are compared, and a row does nothing until faces of a second entity have joined the stack (`scan_t.xent`, `xmixed`).

Cutouts, skyboxes and the alpha pass aren't involved: their spans are whole and z-tested a pixel at a time, which meets any face correctly. `r_draworder 1` keeps the order of the leading edges.

What it costs, over the frames of each demo at 640x480 with `r_threads 0`:

| Demo | Instructions | Cycles |
|---|---|---|
| qbj3 testdemo2 | +0.01% | within noise |
| id1 demo1 | +0.02% | within noise |
| Tershibboleth testdemo1 | +1.8% | +1.5 to 2% |

Most maps never mark a row. Tershibboleth's brush entities overlap all over: the Colosseum's box holds the whole arena with the items in it, and about 650 overlap boxes a frame mark most of the screen.

### Only the leaves the walk entered

The walk stamps every node and leaf it goes into (`keypass`, `r_worldpass`). Pieces in a leaf without the stamp are dropped (`R_RecursiveClipBPoly`), and an entity whose top node wasn't entered is skipped before any of its faces are read (`R_DrawBmodelPolygons`). WinQuake dropped pieces only outside the PVS; with the stamp, pieces in subtrees the frustum or the node tests skipped are dropped as well, which is safe because those are off screen or behind faces with lower keys.

For an unrotated entity whose faces get clipped, each node box of the model's own face tree is first taken down the world BSP while it stays on one side of the planes, with the clipper's 1-unit margin (`R_BoxWorldNode`). If that ends in a solid leaf or in a node the walk didn't enter, none of the faces below are looked at; otherwise their clipping starts there instead of at the entity's top node. On The Immortal Lock's testdemo4 that drops about 21,000 faces a frame without touching a vertex, about 14% of the cycles. None of this has a cvar: it removes only pieces the clipper would have thrown away.

### Depth per tile, read through the key rule

The tiles can't order brush entities by coverage, since they come after the walk. They use depth instead: an entity, a node or a face is hidden when every tile it touches is FULL and the farthest world depth recorded in each of those tiles is nearer, by the 1% margin, than its own nearest point (`R_CoarseOccRunCovered` with depth). Brush faces drawn before it can complete a tile, see [below](#brush-faces-as-occluders). Where that holds, at every pixel the world face drawn there is nearer along that line of sight than any piece of the brush face could be, so by the order above it has the lower key and the scanner shows it. Depth answers the scanner's key question without storing keys. In the alpha pass it is simply the z-test the translucent face would get, so the tests run there too: alk1.2 testdemo1, with its translucent brush models, gains 17% from that.

Storing the key of the face that first covered each tile and comparing keys would work in the main pass as well; depth is used because the alpha pass can use it too.

### The tests, in order

1. **The whole entity** (`R_DrawBrushEntity`, r_main.c): after the frustum test, its world box against the tiles (`R_CoarseOcclusionTestBox`). A rotated entity's box is the cube around the sphere it can turn in (`rmins`, `rmaxs`).
2. **The face tree** (`R_BmodelFaceNode`, r_bsp.c): when every face of the model sits on exactly one node of its own BSP tree (`Mod_SetupFaceTree`, model.c), the faces are found through that tree. Each node's box of the faces below it (`facebounds`) is tested against the frustum and, for unrotated entities, against the tiles, and with `R_BoxWorldNode` when the faces get clipped. The near side of each node goes first.
3. **Each face** (`R_ClipBmodelFace`, `R_UnclippedBmodelFace`): facing us, in this pass, then its projected polygon against the tiles (`R_CoarseOcclusionTestBmodelFace`), which also saves clipping it into the BSP.

In the main pass only entities with alpha 1 are tested; the others are drawn in the alpha pass, where everything is.

### Brush faces as occluders

Opaque brush faces drawn in the main pass fill a second layer of pixel masks and depths (`r_coarse_occ_bpixels`, `r_coarse_occ_bzi`). It's kept apart from the world layer because the world faces drawn first would otherwise leave the depth of what's far behind the brush entity in the tiles it fills, and it has no FULL bits: only the tests with depth read it, and a tile counts as covered when the pixels of both layers that are in front of the tested face cover it (`R_CoarseOccRunUnion`). The world walk's coverage test never reads it. With the face trees walked near side first, a model's near faces can hide its far ones: Tershibboleth testdemo1 (the Colosseum) +13-15%, testdemo2 about 1.5% slower, where only a handful of faces are rejected. The layer is cleared only in frames that use it. The all-FULL fast path stays inlined and only the union is out of line; one out-of-line helper for both cost 1.7% more instructions on The Immortal Lock's testdemo4.

### Left out

- `r_draworder 1` shows the highest key on top instead of the lowest, the opposite of what the tests assume, so brush culling is off there.
- Rotated entities get the whole-entity and per-face tests, not the face-tree box tests or `R_BoxWorldNode`: their face-tree boxes would need rotating.
- Faces of the alpha pass don't fill anything.

## Why Auto means "not BSP29"

On id's maps vis is tight and little of the map is in view at once. There the tests and fills cost more than they save: with `r_coarseocclusion 1` on id1's demo1-3, test1 and eight SDA 100% runs, the renderer takes 9-13% more cycles at 640x480, and 6-13% more with brush and model culling on as well. Big maps need BSP2 or 2PSB to get past BSP29's 16-bit limits, so the format is a cheap sign of a map that will profit, known before the first frame. Auto then also leaves id1 on exactly the code path that [rendering-parity.md](rendering-parity.md) matches against WINQUAKE.EXE, although culling wouldn't change those pixels. Every benchmark map in this document is BSP2.

BSP29 maps built with modern tools, such as sewerjam3's start map, sj3_jitspoe and sj3_sparky, don't get culling under Auto. Setting the cvars to 1 turns it on for them.

## The rule: culling never changes the picture

A culling test may skip only work whose result the rasterizer would throw away: a world face only where faces the scanner will show over it already cover every pixel it could reach, a brush face only where nearer faces do, a model only where the z-buffer would reject every pixel. Every margin points toward drawing:

| Margin | Where | Effect |
|---|---|---|
| 0.01 pixel (`COARSE_OCCLUSION_MARGIN`) | coarse tests and fills | tests look at more tiles, fills mark fewer pixels |
| 1% of 1/z (`COARSE_OCCLUSION_ZI_MARGIN`) | tests with depth | occluders must be clearly nearer |
| near plane | coarse polygons and boxes | anything reaching within 0.01 units of the eye plane isn't tested or filled |
| 2 pixels, 6.25% + 2 units of depth | model test | the rectangle grows, the depth bound recedes |

Culling may change the order of work and where a surface's spans are split, never which surface owns a pixel. Known exceptions:

- **A neighbor's mip level.** A face's mip level comes from the nearest 1/z of the edges it emits (`D_SurfMipLevel`, d_edge.c). When a face is culled, a neighbor that shares an edge with it no longer finds that edge cached as fully clipped and works it out itself, and its vertices count. With the sub-pixel rule on peril3.0's forest, about 100 faces a frame get a nearest 1/z up to 2% higher, which can move one to a finer mip level near a threshold. A neighbor's spans also no longer split where the culled face sat.
- **Brush faces behind brush faces.** Faces that don't cross keep the order of their leading edges, so where two of them meet, the edge sort can give a pixel to the farther one. The brush layer culls the farther face there, toward the right order: over Tershibboleth's testdemo1 (the Colosseum) that's 1,121 pixels, at most 24 in a frame, all single-pixel spans. Over 15,000 frames of alk1.2, qbj3 and id1 demos it's 23 single pixels, on item boxes and small brush models. Tests against the world layer alone change no pixel.
- **`r_draworder 1`.** World culling stays on and hides what the reversed order would show.

## How it was verified

Frame hashes between builds only work where frames repeat, and they don't say why a pixel changed, so three kinds of checks were used:

- **Randomized harnesses.** The real C files compiled against stub headers and run on random scenes, against a double-precision checker that shares no code with either version; comparisons of which surface owns each pixel with culling and without; and mutation tests, where the code is broken on purpose and the harness has to notice.
- **In-run checkers.** A build that runs the old path dry next to the new one for every item and compares, or runs every culled item through the old path expecting it to draw nothing, or draws every culled item anyway as a marked surface that hides nothing from the tests and counts the pixels it gets. Cutouts and skyboxes get spans without being visible, so their z is compared with the z-buffer before the cutout pass; alpha surfaces get all their pixels; the clipper's fast path reverses a piece's edge list, so edges are hashed in any order.
- **Exact dumps and hashes.** With a fixed `host_framerate` and `host_maxfps 72`, demos and saves render the same frames run after run at `r_threads 0`, so per-face pixel sets and per-frame color and z hashes can be compared between builds and thread counts.

## Speed on the test maps

**Culling on against off**: all three culling cvars at 2 against 0, `r_threads 0`, 640x480, on an i5-12600KF. The skips without a cvar (cutouts seen from behind, leaves the walk didn't enter, unsorted cutout edges) stay on in both. Each pair ran at the same time on separate cores, culling on the slower pair, so the gains are if anything understated.

| Map and demo | Culling on | Culling off | On against off |
|---|---|---|---|
| alk1.2 testdemo1 (alk_corrupt) | 125.6 fps | 72.4 fps | +74% |
| The Immortal Lock testdemo3 | 54.3 | 54.8 | -1% |
| The Immortal Lock testdemo4 | 111.6 | 96.1 | +16% |
| Tershibboleth testdemo1 (shib8) | 35.4 | 14.8 | 2.4 times |
| Tershibboleth testdemo2 (shib7) | 59.3 | 24.3 | 2.4 times |
| peril3.0 scene1 / 2 / 3 | 30.3 / 34.9 / 30.9 | 25.4 / 26.3 / 23.3 | +19% / +33% / +33% |

On The Immortal Lock's testdemo3 culling breaks even: the fills, polygon builds and tests cost about what they save. On alk_corrupt and qbj3_radiatoryang, a perfect PVS with `r_coarseocclusion 0` ran slower than the real PVS with culling (see [Tried and rejected](#tried-and-rejected)).

## Limits and known differences

- **Silhouettes.** A tile is FULL only when all 64 pixels are covered, so faces just behind an edge of the nearer geometry survive. On The Immortal Lock two thirds of the faces that enter the edge list still draw nothing, on peril3.0's forest about 85%, half of the hidden cutouts there behind opaque ground.
- **Seams.** The fill's margin leaves a 1-pixel gap where two faces meet within 0.01 pixels of a pixel center; about 3.5% of tiles end the world pass at 62 or 63 of 64 pixels (The Immortal Lock testdemo3).
- **An unexplained over-mark.** A checker found the fill marking 10 pixels over all of The Immortal Lock's testdemo3 that its face doesn't draw. It hasn't been investigated.
- **The near plane.** Faces and boxes within 0.01 units of the eye plane, and models with a corner within 5 units, are never culled.
- **Sky.** World sky faces are never tested, and sky, skybox, cutout and translucent faces never hide anything.
- **Faces with more than 128 edges** are neither tested nor filled.
- **Rotated brush entities** skip the face-tree box tests and `R_BoxWorldNode`.
- **Sprites and particles** aren't occlusion-tested.
- **Threads.** The coarse fills depend on the order of the walk, so they stay on the main thread; model tests run per band and don't save the main thread's lighting and transform. See [rendering-threads.md](rendering-threads.md).
- **Cost on vanilla maps** is why Auto leaves BSP29 alone; on a big BSP29 map it has to be turned on by hand.
- **`r_draworder 1`** shows less than without culling, and **`r_showtris`** turns culling off, so the triangles it shows are what would be drawn without it.

## Tried and rejected

**Prefetching the walk.** The world walk is 5-8% of a frame on one thread on modern maps and runs at 0.6-0.7 instructions per cycle: it waits on memory, half of its misses at the flags of the faces in a node's loop. A leaf's store into each face's `visframe` already works as a free prefetch for the node that later draws the face, which is why dense per-face arrays that kept the walk off `msurface_t` made it slower (+0.15 to +0.84% cycles). Prefetching both children, the plane and the next faces with `__builtin_prefetch` saved 0.4-2.6% of the cycles and gave 0.6-2.7% more fps with threads; a prefetch of the edges in the coarse polygon builder saved another 0.35-1.9%. Both were left out: a compiler builtin is a no-op in the MSVC build without a separate intrinsic, and the port's speedups have to be portable C. The plain-C part was kept: `mnode_t` went from 104 to 80 bytes.

**A perfect PVS.** To see whether rebuilding visibility at load could fix weak vis, a test build recorded, over a demo, every leaf and face that got a pixel from each view leaf, and used that as the PVS on a second run. On alk_corrupt and qbj3_radiatoryang it saved 3-4% and 12-16% of the frame on one thread, and 6-13% fps with threads; real vis computed from regions would do worse than one sampled along the demo's path. On radiatoryang it cut node visits from 8,900 to 3,900 and faces put in the edge list only from 2,700 to 2,500, since the node tests already cull the hidden bulk near the root, and even the per-face variant left 2,100 faces for about 970 visible: faces visible from somewhere in the leaf but not from where the player is. Merging the faces qbsp splits every 240 texels was counted too (37,000 of radiatoryang's 114,000 faces), and not built: it changes the mip level per face and builds whole-face cache blocks at the nearest mip, likely a wash and a visible change.

**Repacking `edge_t` from 72 to 64 bytes.** No consistent gain: walking the active edge list costs about 4 ns per edge whatever the layout, because each edge's address comes from the one before. Only visiting fewer edges helps, which is what moving cutout edges out of the sorted list did.

Smaller ones, each measured:

- **Pixel-level face tests** instead of FULL tiles: safe (0 wrong answers in 16M), and on peril3.0's forest 22,400 rejections a frame instead of 9,300, but the work grows with rows times edges and cost what it saved there, and it was 4% slower on ad and 7% on alk, where faces are big.
- **Brush entities as occluders before the world walk**: sound, but on Tershibboleth testdemo1 it filled 46,700 faces a frame to remove 1,750 of 12,400 world surfaces: 32% slower, testdemo2 15%.
- **A `visframe` test for world cutouts**, with back cutouts after the walk: dropped on-screen fences on maps whose leaves list faces far outside their bounds (a 2-unit slab leaf listing 62 faces from across the room), and saved nothing.
- **Relisting faces into every solid leaf in front of them**, instead of only the leaves they reach: 1,100-3,900 extra entries on Tershibboleth and The Immortal Lock and 184 ms more load on the latter, for no hole anyone had seen.
- **Testing brush faces only after clipping**, to save the tests for faces that end in skipped leaves: 3.3% slower on alk, whose translucent brush models are mostly hidden.
- **A "does it reach a drawn leaf" search for whole brush cutouts**: 7.5% slower.
- **Not testing cutouts**: level on peril3.0 scene1, 3% slower on scene3.
- **A hint from the parent node's center tile** for node tests: skipped a third of them and cost 0.5% more cycles.
- **Caching projected vertices**: half the lookups hit, and the branch on hit or miss ate the gain.
- **Looking for crossings on every row** of every frame, with no box test: 0.3% more instructions on qbj3 testdemo2, which has no brush entities that overlap, and 6% fewer fps on Tershibboleth testdemo1.
- **Comparing faces of one entity too**: they meet only along edges, so all it changes is which face gets the odd pixel on those edges, on id's item boxes among others.
- **Flagging only the faces near an overlap** instead of whole entities, by the face tree's node boxes or by each face's screen rectangle against the overlaps': the tests cost more than the flags saved, 2.5 to 10 billion instructions over Tershibboleth testdemo1.
- **The crossing checks wrapped around the scan's edge functions** instead of inside them: about 18 more instructions an edge on the marked rows.
