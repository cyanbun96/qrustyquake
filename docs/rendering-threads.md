# Threads

How Qrusty Quake spreads the software renderer's work over several CPU cores and still draws exactly the picture one core draws: why the screen is cut into bands, which work goes to worker threads and which stays on the main thread, the ordering rules that keep the surface cache and every pixel the same for any thread count, how the count is picked, and the pitfalls of threading in portable C. Written for engine programmers.

This is the last of five rendering documents. [rendering-parity.md](rendering-parity.md) covers matching WINQUAKE.EXE's pixels, [rendering-color.md](rendering-color.md) the palette, colormap, fog and blending, [rendering-features.md](rendering-features.md) the modern effects, and [rendering-culling.md](rendering-culling.md) how hidden work is skipped; part of that work runs on the threads described here. Cvar names, defaults and menu paths are in [cvars.md](cvars.md).

The test demos that this document refers to are available for download in v1.0.3's GitHub release.

## Contents

- [Summary](#summary)
- [WinQuake, GPU ports and Qrusty](#winquake-gpu-ports-and-qrusty)
- [Settings](#settings)
- [Why screen bands](#why-screen-bands)
- [The frame, thread by thread](#the-frame-thread-by-thread)
- [Workers, bands and jobs](#workers-bands-and-jobs)
- [What runs on the workers](#what-runs-on-the-workers)
- [What stays on the main thread](#what-stays-on-the-main-thread)
- [The ordering rules](#the-ordering-rules)
- [How Auto picks the count](#how-auto-picks-the-count)
- [Pitfalls](#pitfalls)
- [Builds without threads](#builds-without-threads)
- [How it was verified](#how-it-was-verified)
- [Speed on the test maps](#speed-on-the-test-maps)
- [Limits and known differences](#limits-and-known-differences)
- [Tried and rejected](#tried-and-rejected)

## Summary

In a software renderer every pixel is CPU work, and at 1080p and above most of a frame is filling pixels: surface spans, models, fog, the final conversion to the window's pixel format. WinQuake does all of it on one thread. Qrusty cuts the screen into horizontal bands and lets worker threads draw them. The main thread still decides what gets drawn, in the same order as before, and records the drawing as commands for the bands each command touches. One thread at a time runs a band's commands, in the order they were recorded, so every pixel goes through the same operations in the same order as when one thread draws everything.

The hard part is not the pixels but the shared state behind them. The surface cache keeps or drops lit texture blocks depending on the order surfaces are set up in, so the setups stay on the main thread at exactly the points where the single-threaded renderer made them. Everything else follows from one rule: the result must not depend on which thread did a piece of work, or when.

On modern maps at 640x480 the main thread's front end (BSP walk, edge clipping, edge scan, surface setup) becomes the limit once the pixels are spread out. Four kinds of jobs take parts of it: the edge scan runs per band, the per-band record walks of the surface setup run side by side, a run-ahead job builds the coarse occlusion polygons ahead of the world walk, and an emit job clips and emits the world walk's faces while the walk goes on. Together they take peril3.0's forest scenes from 39-51 to 68-86 fps at 640x480 with Auto.

`r_threads -1` (Auto, the default) starts with one worker per CPU but one, at most 6, and tunes the count up to 8 while playing. `r_threads 0` takes the single-threaded paths, and builds without thread support (DOS, TinyCC, the web build) never start a worker. On a 16-thread i5-12600KF, the fastest count draws id1's demos about twice as fast as `r_threads 0` at 640x480 and at 1920x1080, qbj3's testdemo2 three times as fast at 1920x1080, and the heavier maps (ad, The Immortal Lock, Tershibboleth, alk1.2) 1.4 to 1.8 times as fast at 640x480, where the main thread is the limit. Auto comes within 2% of the fastest count, see [Speed on the test maps](#speed-on-the-test-maps).

## WinQuake, GPU ports and Qrusty

| | WINQUAKE.EXE | QuakeSpasm-Spiked | Ironwail 0.8.3 | Qrusty |
|---|---|---|---|---|
| CPU threads drawing a frame | one | one, plus a thread that builds the world's draw batches when the PVS changes (`r_scenecache`) | one | the main thread and up to 64 workers |
| Where the parallel work is | nowhere | the GPU | the GPU, which also culls the world in compute shaders | screen bands and jobs on the workers |
| Other threads | none | sound (SDL), DNS lookups | sound (SDL), background saves, the map list, mod downloads | sound (SDL) |

GPU ports have no need to thread their renderers: the CPU's part of a frame is building and submitting batches, and the pixels are filled by thousands of GPU cores. For Qrusty the threads are what the GPU is for those ports, with one difference: the picture has to be the one a single thread draws, pixel for pixel, including everything that depends on order, such as which lit blocks the surface cache keeps.

## Settings

`r_threads`, Graphics → Performance → Multithreading in the menu, sets the workers: -1 Auto (the default), 0 off, N that many. The menu offers Auto, Off and 1 up to one less than the CPU count; the console takes up to 64. A new value takes effect at the next frame. `r_threads` is saved in config.cfg. On the command line, `+r_threads -1` doesn't work: the `+` commands of the command line end at a word that starts with `-` (`Cmd_StuffCmds_f`), so the cvar gets no value. Use the console or a cfg.

`timedemo_threads <demo> [most]` runs the demo with each `r_threads` from 0 to `most` (by default the most Auto would try), then with -1, and prints a table of fps with the count Auto ended on. Running it again stops it. `r_threads` is put back afterwards.

`r_showtris` draws on one thread, since its debug lines are drawn in the middle of models. `r_draworder 1` scans the edges on the main thread (its backward span generation has no band version), and the bands still draw. With `developer 1`, Auto prints each decision it makes.

## Why screen bands

Before the bands were built, a throwaway prototype measured what threads could give. It drew fog, the composite and the opaque, cutout, sky and skybox spans on workers and left the BSP walk, edges, models, water, the alpha pass and surface cache builds on the main thread. On qbj3's testdemo1 it went from 17.9 to 32.1 fps at 3840x2160 (x1.8) and from 46.4 to 68.0 at 1920x1080 (x1.46), with no gain past 6 threads.

Two ways of cutting the work were tried there:

- **A job per surface** barely scaled. A few huge surfaces dominate a frame (a floor, a sky, a wall in front of the player), and a job can't be smaller than its surface.
- **Screen bands with in-order command lists** scaled. Each band gets a similar share of the pixels whatever the scene, and the order of the list is the order in which a pixel sees its operations, so no pixel needs a lock or a depth order to come out right.

The prototype also showed what threads can't help with: the skybox path and the GPU upload in `SDL_UnlockTexture` (the indexed GPU present has since removed most of the latter, see [rendering-color.md](rendering-color.md)). And it showed why order matters: its deferred jobs could draw from a surface cache block after it was evicted. [The ordering rules](#the-ordering-rules) are what it takes to prevent that.

The bands are rows of the whole screen, four per active worker, at least 2 rows each and at most 1024 bands (`R_SetupBands`, r_thread.c). Any thread can take any band that has commands waiting, so a worker that finishes early takes another band.

## The frame, thread by thread

The diagram shows a frame with workers. The left column is the main thread's own call tree. An arrow is work it hands to the workers: a job, which a worker runs while the main thread goes on, or a band command, which a worker draws as soon as it's published. The letter is the subsection of [What runs on the workers](#what-runs-on-the-workers) that covers it.

```
main thread                                       workers
SCR_UpdateScreen
 |-- R_RenderView
 |    |-- R_ThreadsBeginFrame
 |    |-- R_ThreadsFPEnv
 |    |-- R_EdgeDrawing
 |    |    |-- R_RenderWorld
 |    |    |    |-- R_WalkBegin              -->  R_EmitFaceJob       E
 |    |    |    |-- R_RunAheadBegin          -->  R_RunAheadJob       D
 |    |    |    '-- R_RecursiveWorldNode                              D E
 |    |    |-- R_DrawBEntitiesOnList
 |    |    '-- R_ScanEdges
 |    |         '-- R_ScanBands              -->  R_ScanBandJob       B
 |    |              |-- R_ScanBand                                   B
 |    |              |-- R_RecordJob         -->  D_RecordBandJob     C
 |    |              '-- D_DrawSurfaces      -->  D_SurfCmd           A C
 |    |-- R_DrawEntitiesOnList
 |    |    |-- R_DrawAliasEntity
 |    |    |    '-- D_PolysetEndModel        -->  D_AliasCmd          A
 |    |    '-- R_DrawSprite
 |    |         '-- D_DrawSprite             -->  D_SpriteCmd         A
 |    |-- R_EdgeDrawing
 |    |    |-- R_RenderWorld
 |    |    |-- R_DrawBEntitiesOnList
 |    |    '-- R_ScanEdges
 |    |         '-- R_ScanBands              -->  R_ScanBandJob       B
 |    |              '-- D_DrawSurfacesAlpha -->  D_SurfCmd           A
 |    |-- R_DrawViewModel
 |    |    '-- D_PolysetEndModel             -->  D_AliasCmd          A
 |    |-- R_DrawParticles
 |    |    '-- D_EndParticles                -->  D_ParticleCmd       A
 |    |-- R_DrawTranslucentModels
 |    |    '-- R_DrawAliasEntity
 |    |         '-- D_PolysetEndModel        -->  D_AliasCmd          A
 |    |-- R_DrawViewModel
 |    |    '-- D_PolysetEndModel             -->  D_AliasCmd          A
 |    |-- R_DrawFog                          -->  R_FogCmd            A
 |    |-- D_WarpScreen                       -->  D_WarpCmd           A
 |    '-- R_ThreadsEndFrame
 |-- Sbar_Draw
 |-- SCR_DrawConsole
 |-- M_Draw
 '-- VID_Update
      |-- VID_CompositeFrame                 -->  VID_CompositeCmd    A
      |-- R_ThreadsFrameDone
      |    '-- R_TuneFrame
      '-- SDL_RenderPresent
```

Everything without an arrow stays on the main thread, see [What stays on the main thread](#what-stays-on-the-main-thread). Band commands start drawing while the main thread is still working further down the frame. The main thread waits for a job where it needs the result: `R_ScanBands` waits for each band's scan job and for the record jobs before each setup walk, and at the end of `R_RenderWorld` the run-ahead is stopped and the emit job waited for. It draws bands itself while it waits for them in three places: before the warp in `D_WarpScreen`, in `R_ThreadsEndFrame`, and after recording the composite in `VID_CompositeFrame`. `R_ThreadsBeginFrame`, `R_ThreadsFPEnv`, `R_ThreadsEndFrame` and `R_ThreadsFrameDone` are described under [Workers, bands and jobs](#workers-bands-and-jobs), `R_TuneFrame` under [How Auto picks the count](#how-auto-picks-the-count), and what keeps the picture the same as with one thread under [The ordering rules](#the-ordering-rules). With `r_threads 0` nothing is handed over: the edges are scanned from the top on the main thread, and each function draws where it would have recorded.

## Workers, bands and jobs

All of this is in r_thread.c. The engine uses SDL3's threads, semaphores and atomics, nothing else.

**Workers.** `R_StartWorkers` creates threads named `qq_render` with 4 MB stacks (`R_STACKSIZE`: the alias rasterizer keeps a span per screen row on the stack). A worker loops in `R_Work`: first any job nobody has taken, then any band with commands waiting. When it finds nothing for 50 µs (`R_SPINNS`), it sleeps on its semaphore (`R_Sleep`). Publishing a band's commands wakes one sleeper if any active worker sleeps (`R_BandPublish`); publishing jobs wakes all active workers (`R_JobsPublish`). The pool only restarts when the requested count changes; with Auto it holds the most workers Auto may try, and those not drawing this frame sleep.

**Bands.** A band (`rband_t`, padded to 128 bytes so workers polling it don't share lines) is a linked list of commands with three counters: commands published, commands run, and a lease. A thread runs a band only after taking its lease by compare-and-swap, and runs the published commands from where the last holder stopped (`R_RunBand`). `R_BandAdd` appends a command, `R_BandPublish` makes the appended ones visible, and `R_RowsAdd` adds one command to every band its rows touch and publishes them. While a band's commands run, `d_bandy0` and `d_bandy1` (thread-local) hold its rows, and the draw functions whose work can reach past a band (triangles, particles, sprites, fog, the warp, the composite) clip to them.

**Jobs.** A job (`rjob_t`) is a function any thread may run, the main thread too while it waits: up to 2048 a frame (`R_MAXJOBS`). `R_JobTry` adds one if there's room, `R_JobAdd` runs it at once if there isn't, `R_JobWait` waits for one and runs it itself if no worker has started it, `R_JobTakeBack` takes back one nobody has started, and `R_JobCancel` takes it back or waits for it. The result of a job may not depend on which thread ran it.

**Frame memory.** Commands and their data come from per-thread arenas (`R_FrameAlloc`), emptied at the start of the next frame. An arena that runs out gets a bigger one; the old one is kept until the frame is over, since commands point into it.

**The frame's edges.** `R_ThreadsBeginFrame` first waits for anything a cut-short frame left (a `Host_Error` can leave one), cancels its jobs, picks the worker count, cuts the bands and wakes the workers. `R_ThreadsFPEnv`, called right after `R_RenderView` sets round-toward-zero, takes the floating-point environment every thread installs before it runs a band or a job. `R_ThreadsEndFrame` helps draw until every band is done; the workers then stay awake for the composite, and `R_ThreadsFrameDone` lets them sleep.

**Waiting.** The main thread has two ways to wait for the workers. `R_ThreadsSync` publishes everything and only waits. `R_ThreadsHelp` publishes and draws bands itself while it waits. Running band commands overwrites the thread's draw state (gradients, cache block, rasterizer variables), so the main thread only helps where its own draw state isn't in use: at the end of the frame, before the warp, in the composite. Everywhere else it syncs.

**Syncs elsewhere.** Anything that frees or moves memory the workers may be drawing from waits first: `Cache_Free` and `Cache_Move` (zone.c), `Host_Error`, `Host_ClearMemory`, `D_FlushCaches`, `D_AllocCaches`, `VID_AllocBuffers`, `R_FogMarkAlloc` and `R_SpanBuffer` when they reallocate. `VID_SetMode` puts the workers to sleep, since the bands are cut for the old size.

## What runs on the workers

### A. Span drawing and the other band commands

Each command carries everything it draws with, so that it draws the same on any thread at any time:

| Command | Recorded by | What it carries |
|---|---|---|
| `D_SurfCmd` (d_edge.c) | the surface walks, see below | a set-up surface (`dsurf_t`: kind, span type, gradients, cache block, sky view, water state) and its spans in that band |
| `D_AliasCmd` (d_polyse.c) | `D_PolysetBeginModel` to `D_PolysetEndModel` | colormap, alpha, colored light table, the model's projected vertices and triangles, clipped triangles separately |
| `D_SpriteCmd` (d_sprite.c) | `D_DrawSprite` | gradients and the sprite's spans |
| `D_ParticleCmd` (d_part.c) | `D_EndParticles` | the projected particles whose rows touch the band, in the order they came |
| `R_FogCmd` (d_fog.c) | `R_DrawFog` | nothing: the fog tables are fixed for the frame |
| `D_WarpCmd` (d_scan.c) | `D_WarpScreen` | nothing: the row and column tables are set before it's recorded |
| `VID_CompositeCmd` (vid_sdl.c) | `VID_CompositeFrame` | nothing: converts the band's rows of the four layers to the window's pixels |

`D_SetupSurf` works out how a surface's spans are drawn and `D_DrawSurf` needs nothing else. Without workers the same code sets up and draws at once (`SURFS_DRAW`); with them, the set-up surface is kept for the rest of the pass and its spans are handed out per band.

A model's draw command tests, per band, the part of its screen rectangle inside the band against the z-buffer at the moment the band gets to it (the `r_entocclusion` test of [rendering-culling.md](rendering-culling.md#d-models-the-z-buffer-test)). The band has drawn everything before the model by then, so the answer is the one the z-test of each pixel would give. The main thread still lights and transforms the model.

The warp reads rows from every band, so `D_WarpScreen` helps until all bands are drawn before it records its command. The composite runs on the workers only where the CPU converts to a 32-bit window format; the 8-bit GPU upload and SDL's scaled blits stay on the main thread.

### B. The band scan

`R_ScanEdges` (r_edge.c) is WinQuake's edge scanner: it walks the screen from the top, keeps the active edges sorted by u, and generates the spans of the nearest surface at each crossing. With workers (and `r_draworder 0`) the rows are scanned per band, each band on any thread.

1. **Carrying edges.** `R_EmitEdge` (r_draw.c) puts each edge on the row where it starts, as before, and also onto the carry list of every later scan band it reaches (`R_CarryEdge`). Scan bands are the draw bands, merged in whole multiples if there would be more than 256.
2. **Scanning a band.** `R_ScanBand` works in scratch of its own (`scratch_t`, by thread): it numbers the surfaces it meets and copies them (`R_BandSurf`), copies the edges it carries, sets them up as they'd be on its first row, and scans its rows with the same span generator as the main scan. It keeps its spans per draw band, sorted by surface (`R_BandWindow`), and counts the spans of each row.
3. **Starting mid-screen.** An edge's u is a 64-bit fixed-point value stepped by adding u_step, so on any row it is exactly its first u plus the rows since times u_step, with no drift. What a band can't compute from one edge is the order of edges with the same u, which comes from history: insertion puts an edge before others with its u, stepping moves edges past each other. `R_CarryCmp` puts carried edges in the order stepping would have left them: by u, then the larger u_step first, then the later start first, then by the key `R_SortNewEdges` would have given them. New edges of a row get `R_SortNewEdges`' order as in the main scan (`R_BandRow`). A band that starts inside a span of a surface whose edges don't balance is scanned again with that surface's state from the band above.
4. **Replaying.** The main thread scans band 0 itself, then goes through the bands in order, waiting for each one's job (`R_ScanBands`). It adds up the span counts row by row, and wherever the scan from the top would have flushed its span buffer, it flushes: hands over the spans up to that row and runs a setup walk. At the end of each draw band it hands over that band's spans. So the surfaces are set up at the same rows, in the same order, as with one thread.

### C. Record jobs

At a band's end or a flush the spans go to the surface walk of `D_DrawSurfaces` (d_edge.c), which has three modes. `SURFS_RECORD` goes through the surfaces that got spans in one band, sets up those that need no cache block built, and hands their spans to the band at once; the others are recorded to wait. `SURFS_SETUP` is the setup walk at a flush: it sets up, in the single-threaded order, every surface that got spans in any band since the last flush, building cache blocks as it goes, then publishes what the bands recorded as far as their surfaces are set up (`D_PublishRecords`). Handing a band's ready surfaces to the workers at once, instead of only after the setup walks, is worth 5-11%.

Between two setup walks the surface cache doesn't change, so the record walks of the main pass can run side by side: each draw band's is a job (`D_RecordBandJob`, `R_RecordJob`). They only look up blocks, never build them (`d_nobuild`). Two jobs can meet one surface, so `D_SetupSurf` claims a surface by compare-and-swap before it sets it up (`r_surfscan`, `D_BUSY`) and keeps the result for the rest of the scan. The blocks a job found are marked as used in this frame by the main thread once the jobs are done (`D_StampBlocks`), since a brush face cut by the world's leaves is a surface per piece, all with one block. Lazily built tables (the color mixing table, a sky's tables, water tables) and console prints go through a mutex (`D_Lazy`).

The alpha pass and `r_drawflat` record on the main thread: the alpha pass sorts its surfaces back to front first.

### D. The run-ahead

While the main thread walks the world BSP, a job walks the same tree in the same order without the occlusion tests (`R_RunAheadJob`, r_bsp.c) and builds the coarse occlusion polygon of each face it comes to (`R_CoarsePreFace`, r_coarse.c). The polygons go into a slot per face, stamped with the frame; the walk takes a slot when its stamp is current (`R_CoarseOccTestFace`) and builds the polygon itself otherwise. The job marks the faces of the leaves it enters itself, and skips subtrees the walk found hidden this frame or the last (`R_FoundHidden`, `r_prehidden`): they're likely hidden again. It never decides anything; it only computes ahead what the walk would compute. The slots, 88 bytes per world face, are only allocated once a run-ahead starts: 16.5 MB on peril3.0's country map, 146 MB on The Immortal Lock.

### E. The world-walk emit job

Without workers, `R_RenderFace` clips and projects a face's edges and puts them into the edge list (`R_EmitFace`) before the walk goes on. With workers, the walk hands the face to a job through a ring of 4096 faces (`R_QueueFace`, `R_EmitFaceJob`, r_draw.c), published 32 at a time, and the job emits them in the order they came. The job has its own `edge_p`, `surface_p` and polygon count (thread-local), handed over at the start and end of the walk (`R_WalkBegin`, `R_WalkEnd`).

Two things the walk does right after emitting a face had to be arranged differently:

- **Keys.** The walk takes each world face's key after the occlusion test and before emission, so it doesn't wait for the job (`r_q.walking`). A face that doesn't go in leaves a gap in the keys. One thread works the same way, so the frames are the same.
- **Fills.** The coarse occlusion fill of a face must only happen if the face went in, and whether it goes in can depend on earlier faces: `R_EmitEdge` caches an edge that was wholly clipped away, and a face whose edges were all cached that way emits nothing. `R_EmitSure` proves for most faces that one of their edges can't have been cached that way: one that a view plane cuts and that keeps a piece inside all four by a margin, or one inside all four that crosses a pixel row. With a bound on the room left in the edge and surface buffers (`R_QueueRoom`: every face before it takes at most a surface and its edges plus one), the walk fills right away. Otherwise it waits for the job to get to that face (`R_QueuedIn`). A polygon that covers no row fills nothing, so it needn't wait. The run-ahead computes `R_EmitSure` too, for the opaque faces it builds.

If no worker has taken the job when the walk needs it, the walk takes it back and emits the rest itself (`R_QueueStall`). The job is added with `R_JobTry`, not `R_JobAdd`: run in place when the job table is full, it would wait forever for faces the walk can't queue while it runs.

## What stays on the main thread

- Frame setup, `R_MarkLeaves`, the fog tables for the frame.
- The world walk itself: the PVS, frustum and coarse occlusion tests of nodes and faces, keys, and the coarse fills. The fills depend on the order of the walk (a tile's depth only changes for pixels nobody covered before), so they can't move to another thread without changing which faces are culled. See [rendering-culling.md](rendering-culling.md).
- Brush entities: their culling, clipping into the world and emission, and the skybox's.
- The replay of the band scan and every setup walk, so every surface cache build.
- Models: lighting, transform, clipping and triangle setup; the workers only rasterize.
- Sprites' and particles' projection.
- The alpha pass's record walk.
- The 2D layers (status bar, console, menus, CSQC), the GPU upload and the present.

On heavy maps at 640x480 this is the frame time: the main thread is busy all frame and the workers wait for it, see [Speed on the test maps](#speed-on-the-test-maps).

## The ordering rules

Pixel equality with one thread means: for any thread count, every pixel and every z value of the 3D view is what `r_threads 0` gives, and the surface cache holds the same blocks afterwards, so the next frame starts from the same state. The rules:

1. **One band, one thread, recording order.** A band's commands run on one thread at a time and in the order the main thread recorded them, which is the order one thread would have drawn them. Every pixel belongs to one band. A command that reads other bands' pixels (the warp) waits for all of them.
2. **Commands carry their state.** What a command draws with is captured when it's recorded (`dsurf_t` with its gradients, `aliascmd_t`, the particle and sprite copies). The state draw functions write is thread-local (`Q_TLS`: gradients, `cacheblock`, the alias rasterizer's variables, the coarse polygon being built). Setup code must never read thread-local state a draw function writes, see [Pitfalls](#pitfalls).
3. **One floating-point environment.** Every thread installs the main thread's environment, round-toward-zero included, before it runs a band or a job; new threads start with round-to-nearest, and z then comes out off by one. Targets that can't round toward zero are in [rendering-parity.md](rendering-parity.md#limits-and-known-differences).
4. **The surface cache fills in the single-threaded order.** What the cache keeps depends on the order of `D_CacheSurface` calls: `r_lerplightstyles` keeps a block while its light stays within a tolerance, the rover evicts in allocation order, the cache doubles when it thrashes, and the RAM icon shows on thrashing. So blocks are only built in the setup walks, at the single-threaded flush points, in the single-threaded surface order.
5. **Early only when nothing can change.** A band's surface goes to the workers before the setup walk reaches it only if it needs no block (sky, skybox, solid, the background, unlit water) or its block is one a rebuild now would make: its light adjustments equal the current ones exactly, not just within the tolerance (`D_CacheExact`). A block kept by tolerance could be lost and rebuilt with new light before the single-threaded renderer would have drawn from it. Records are published only once their surface is set up and still valid (`D_SetUpEarly`, `D_SurfStillValid`), and in band order, so a band stops at its first surface that isn't. A cutout goes early only if no main-pass surface of its band walk had to wait, since cutouts are drawn over the main pass, and an alpha surface only if none before it had to.
6. **No block changes under a worker.** Each block records the last frame it was drawn from (`D_UseBlock`). Before `D_SCAlloc` evicts, or `D_CacheSurface` rebuilds, a block drawn from in this frame, `D_SurfCacheHazard` publishes what's ready and waits for the workers. The stamp is a 31-bit field next to the 1-bit dlight flag in `surfcache_t`: a new field would have changed every block's size, and with it when the cache wraps and thrashes.
7. **The band scan replays the scan from the top.** Same spans, same flush rows, same setup order, as described [above](#b-the-band-scan).
8. **Jobs compute, they don't decide.** The record jobs only look up blocks between two setup walks, the run-ahead only builds polygons the walk would build, the emit job emits in walk order. Culling decisions stay with the main thread in walk order, and the model test per band gives the answer of the per-pixel z-test.
9. **Shared tables change only between frames.** The fog tables are rebuilt in `R_FogSetupFrame`, after `R_ThreadsBeginFrame` has waited for the last frame's commands. Tables built on first use are built by setup code under the `D_Lazy` mutex, before any command that reads them is published.

## How Auto picks the count

`R_ThreadsCPUs` is SDL's logical CPU count, limited on Linux by the process's affinity mask (`sched_getaffinity`), so `taskset` and containers count. Auto tries at most `CPUs - 1` workers, capped at 8 (`R_ThreadsAutoMax`), and starts with at most 6 (`R_AutoStart`). Those numbers come from a matrix run with `taskset` on 1 to 16 CPUs of an i5-12600KF (P-cores, their hyperthreads, E-cores): the best fixed count was about one per CPU but one on small sets, and 6 to 8 on 12 to 16.

While playing, `R_TuneFrame` times each frame from `R_ThreadsBeginFrame` to `R_ThreadsFrameDone`, just before the present, so vsync waits don't count. Every so often it runs a trial: windows of at least 12 frames and 30 ms (the first two frames not counted) alternate between the current count and one worker more or less, 6 trial windows between 7 current ones. Each trial window's median frame time is compared with the two current windows around it, so a scene that changes slowly favors neither. The trial count is kept if its median ratio is at least 2% faster and it won at least 5 of the 6 windows; a trial whose first two windows are both more than 5% slower is dropped early. A kept count tries the same direction again 30 frames later. A failure tries the other direction 30 frames later, and after two failures in a row the wait starts at 120 frames and doubles each time, up to 3600. A new map or screen size starts over 30 frames later.

On that matrix Auto comes within 0-5% of the best fixed count everywhere, mostly 1-2%, and never below `r_threads 0` (fps at `r_threads 0` / the best fixed count / Auto):

| CPUs | Demo | r_threads 0 | Best | Auto |
|---|---|---|---|---|
| 16 | id1 demo1, 640x480 | 827 | 1523 | 1513 |
| 16 | qbj3 testdemo2, 1920x1080 | 74 | 207 | 206 |
| 4 E-cores | id1 demo1 | 487 | 829 | 812 |
| 2 cores | id1 demo1 | 826 | 1148 | 1086 |
| 1 | id1 demo1 | 752 | 752 (0 workers) | 765 |

**Sleeping.** Workers that spin while waiting cost nothing with spare CPUs and collapse when there are more workers than CPUs: 6 workers on 4 CPUs drew id1 demo1 at 884 fps spinning against 1181 sleeping, on 2 CPUs 285 against 520. Sleeping after 20 to 100 µs without work measured the same; after 2 ms was worse. The lost-wakeup race is closed by order: a worker counts itself as a sleeper, then looks for work once more before it waits, while `R_BandPublish` publishes before it looks at the count, so one of them sees the other (`R_Sleep`).

**timedemo_threads** exists to compare machines: it gives the curve for one demo on the machine it runs on, and the count Auto settles on for it.

## Pitfalls

Each of these is a way threading in portable C goes wrong without a crash.

**A release barrier SDL doesn't give.** `R_RunBand` publishes a band's progress and frees its lease with `SDL_SetAtomicInt`. SDL documents its modifying atomics as full barriers, but that one is `__sync_lock_test_and_set`, which GCC compiles as an acquire barrier only: `swpa` on ARM64 with LSE, `amoswap.w.aq` on RISC-V (still so in GCC 16.2). Clang (`swpal`), MSVC and every x86 give a full barrier, so it never shows on the usual test machines. With a GCC-built SDL on those CPUs, the next lease holder could see the new count with an old `cur` and run some commands twice and skip others, and the pixels, z and cutout buffer one thread drew could reach the next one late. A release fence (`SDL_MemoryBarrierRelease`) comes before both stores, and every place that publishes data for another thread has an explicit release before and acquire after. What matters is the compiler that built SDL, not the engine's. Lesson: don't take ordering from a library's atomic exchange; fence the data you publish, and check the instructions on the targets you claim.

**A race on a value that never changes.** An earlier version of the fog code rebuilt its tables whenever the fog, the view or the palette changed, rewriting a palette index while workers read it to fog the sky. It always wrote the value already there, so nothing ever showed, but ThreadSanitizer flagged it, and it is still a data race: undefined in C11, and noise that hides real reports. The fog tables are now rebuilt only in `R_FogSetupFrame`, after `R_ThreadsBeginFrame` has waited for the workers. Lesson: tables the workers read change only at points where no worker runs, whatever the new value is.

**False sharing in the world walk.** With the emit job, the walk and the job run on two threads, and each wrote globals for every face that sat on cache lines the other one read for every face: the job's `edge_p`, `surface_p` and polygon count, the walk's `c_faceclip`, `r_currentkey`, coarse polygon state and `winquake_surface_liquid_alpha`. About 2 ms a frame on peril3.0's scene1 went into moving those lines back and forth. It was found by grouping the symbols by line in `nm -n` output, with a script listing the globals each call tree writes, and proven by moving them apart with a GCC section attribute in a test build. The fix is portable: the per-face globals are thread-local, the job's are handed over at the start and end of the walk, and the queue's fields are one struct with pads between what each side writes. Lesson: in C the linker decides which globals share a line; anything written per item on one thread must not sit next to something read per item on another.

Smaller ones, each with the rule that came out of it:

| Pitfall | Cause | Rule |
|---|---|---|
| z off by one on workers | new threads start with round-to-nearest | each thread installs the main thread's FP environment |
| a late thread read a band being reset | lease taken after the pending check, with no re-check | check again after the compare-and-swap |
| draw state clobbered mid-setup | the main thread ran band commands while setting up a surface | `R_ThreadsSync` only waits; `R_ThreadsHelp` only where the main thread's draw state is free |
| unlit water drawn with another face's light | `D_TurbSetup` copied thread-local `turblight`, which only the lit path wrote, so unlit water took whatever the last draw on the main thread left there | setup fills each command's own state |
| cache block stamps raced | record jobs stamped blocks as they found them | the main thread stamps them after the jobs (`D_StampBlocks`) |
| deadlock risk | `R_JobAdd` runs a job inline when the table is full | the emit job uses `R_JobTry` |
| Android refused to start the Termux build | Bionic needs TLS aligned to 64 bytes on arm, arm64 and riscv | a 64-aligned thread-local anchor |

## Builds without threads

`Q_TLS` is the one non-standard keyword, defined per compiler in defines.h: `__declspec(thread)` for MSVC, `__thread` otherwise. TinyCC has no thread-local storage and DOS has no preemptive threads, so for them `Q_TLS` is empty and `Q_NOTHREADS` is defined. Their `R_StartWorkers` starts nothing, `r_threads -1` stays at 0 silently, and a count asked for prints "r_threads: this build has no thread support". DJGPP has no `fenv.h` either, so for DOS sysincludes.h defines the few names r_main.c and r_thread.c use on the x87 control word.

The web build is compiled without pthreads against an SDL3 built with `SDL_THREADS_DISABLED`. Emscripten's pthread stub reports one CPU, so Auto tries 0 workers and the menu offers only Auto and Off. A count typed in the console fails at the first semaphore and prints "r_threads: 0 of N threads started: SDL not built with thread support". `Q_TLS` stays `__thread` there.

Without workers `r_threaded` is never set, and every path takes the single-threaded branch: surfaces are set up and drawn in one walk, edges scanned from the top, models drawn as they're set up. The threaded code costs those builds and `r_threads 0` under 0.5% in cycles.

## How it was verified

The aim is the same picture at any thread count, which can be checked frame by frame where frames repeat. Test builds hash color and z over the 3D view every frame (FNV, over `scr_vrect`; the border and the composite hold the fps counter and notify timing, which differ run to run) and compare `r_threads 0` with N workers over whole demos and saves. Timedemos run with `host_framerate 0.0138`, saves with `host_maxfps 72` as well, and `rand` is stubbed to a constant. Each change is also compared at `r_threads 0` with the code before it, so the threaded code doesn't change the single-threaded picture either.

The runs cover id1's demos with the fog, particle and alpha styles, water warp, `r_drawflat` and `r_draworder`, resolutions from 320x200 to 3840x2160 and odd sizes, the heavy maps' demos and saves, 1 to 40 workers (including 2-row bands), 6 workers on 2 and 4 CPUs, and `r_threads` or Auto changing the count mid-demo. A few frames differ between runs even with one thread (for example the frame after `r_alphastyle` changes) and are left out. Jobs that compute ahead are checked in test builds against the main thread's own results: every `R_EmitSure` claim and every run-ahead polygon.

ThreadSanitizer needs SDL's atomics replaced with `__atomic` builtins in the test build; SDL's library isn't instrumented, and otherwise reports hundreds of false races. ASan and UBSan stress runs move the camera to random leaves and toggle about 80 cvars, `r_threads` from -1 to 40 among them, with mode changes, cache flushes, render scale and view size changes.

Small speed changes are measured with paired runs and `perf stat` cycles and instructions, since unpaired fps on a desktop drifts by several percent.

## Speed on the test maps

**By thread count**: `timedemo_threads` on an i5-12600KF (6 P-cores with hyperthreads, 4 E-cores, 16 logical CPUs), dummy video driver, no sound, unpinned, light desktop load. One run per count; the fastest fixed count is in bold.

At 640x480:

| Demo | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | Auto | Best / 0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| id1 demo1 | 1282 | 1802 | 2160 | 2405 | 2581 | 2625 | **2678** | 2653 | 2623 | 2666 (6) | 2.09 |
| id1 demo2 | 1299 | 1864 | 2274 | 2550 | 2675 | 2814 | **2844** | 2832 | 2843 | 2870 (5) | 2.19 |
| id1 demo3 | 1203 | 1680 | 2026 | 2256 | 2367 | 2428 | **2448** | 2370 | 2325 | 2404 (5) | 2.03 |
| qbj3 testdemo2 | 360 | 481 | 628 | 710 | 739 | 756 | 762 | 764 | **769** | 769 (6) | 2.13 |
| ad testdemo1 | 128 | 164 | 196 | 203 | 210 | 212 | **214** | 211 | 213 | 213 (6) | 1.66 |
| The Immortal Lock testdemo4 | 117 | 137 | 170 | 178 | **182** | 179 | 180 | 182 | 180 | 181 (7) | 1.56 |
| Tershibboleth testdemo2 | 61.4 | 70.1 | 80.6 | 82.8 | 84.1 | 84.1 | 83.6 | **84.3** | 82.6 | 83.2 (5) | 1.37 |
| alk1.2 testdemo1 | 130 | 180 | 211 | 223 | 229 | 233 | 234 | 233 | **234** | 232 (8) | 1.80 |

At 1920x1080:

| Demo | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | Auto | Best / 0 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| id1 demo1 | 237 | 313 | 392 | 414 | 440 | 460 | 462 | **466** | 461 | 464 (6) | 1.97 |
| id1 demo2 | 237 | 313 | 399 | 423 | 449 | 463 | 477 | **477** | 475 | 471 (7) | 2.02 |
| id1 demo3 | 237 | 308 | 376 | 408 | 432 | 452 | 459 | 460 | **464** | 455 (7) | 1.96 |
| qbj3 testdemo2 | 96.7 | 148 | 192 | 232 | 255 | 273 | 279 | 287 | **293** | 295 (8) | 3.03 |
| ad testdemo1 | 43.5 | 61.1 | 77.9 | 87.3 | 92.3 | 94.6 | 94.5 | **96.4** | 96.0 | 95.3 (6) | 2.22 |

Auto is the `-1` run at the end of each sweep, with the count it ended on; it came within 2% of the fastest fixed count on every demo, about what one run varies. The id1 demos and qbj3 testdemo2 at 640x480 draw about twice as fast at the best count; most of that comes with the first four workers. ad, The Immortal Lock, Tershibboleth and alk1.2 gain 1.4 to 1.8 times at 640x480 and flatten out from 4 or 5 workers, where the main thread's front end becomes the frame time. At 1920x1080 the pixels dominate and qbj3 testdemo2 was still gaining at 8, the most Auto tries on this CPU; more weren't measured.

## Limits and known differences

- **The main thread.** The world walk with its culling, brush entities, model setup and every surface cache build stay on one thread. On peril3.0's forest about 90 waits a frame for the emit job remain, mostly on the room bound near the end of the walk.
- **Composite and present.** The GPU upload and the present are the main thread's, and on the 32-bit path SDL's own texture upload can't be spread out.
- **`r_draworder 1`** scans on the main thread, **`r_showtris`** draws everything there.
- **`r_speeds`**' "Entities occluded" stays at 0 with workers, since the model test happens per band.
- **Model culling with threads** saves only the rasterizing, not the lighting and transform.
- **Auto** counts logical CPUs and times frames: it doesn't know P-cores from E-cores or hyperthreads, and load from other programs can make a trial win or lose, which the 5-of-6 rule makes rare.
- **Memory.** Spans stay until the workers are done, so the span buffer is four times bigger with workers; each band keeps its own span chunks, edge copies and records; the run-ahead slots take 88 bytes per world face.
- **Up to 64 workers** (`R_MAXWORKERS`), 1024 bands, 256 scan bands, 2048 jobs a frame.

## Tried and rejected

- **A job per surface** (in the prototype): a few huge surfaces set the pace.
- **Workers that never sleep**: fine with spare CPUs, half the speed or worse with more workers than CPUs.
- **Fewer Auto workers**: CPUs/2 - 1, capped at CPUs - 2, lost 10-30% on 2 to 6 CPUs; a tuner that preferred fewer workers unless they were slower drifted down on noise from other programs.
- **Threading the coarse fills**: the fills depend on walk order, and any culling that depends on thread timing changes neighbors' mip levels and span splits ([rendering-culling.md](rendering-culling.md#the-rule-culling-never-changes-the-picture)), so `r_threads N` would no longer match `r_threads 0`.
- **Stamping every finished node for the run-ahead**, not just hidden ones: cost more than it saved.
- **One helper for `R_ThreadsSync` and `R_ThreadsHelp`**: 0.07% more instructions with one thread from changed code layout, in code that barely runs there.
