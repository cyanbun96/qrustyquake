# Console variables

Every console variable (cvar) in Qrusty Quake v1.1.0, what it does, where the menus set it, and where it comes from.
Console commands and command-line options are not covered here.

**Default** is the value on a fresh start. **Saved** cvars are written to config.cfg and kept between sessions.

**Menu** paths start at the main menu. *Modern* is Options → Modern Options, and *Display*, *Graphics*, *Gamepad*, *Custom HUD*, *Palette* and *Sound* are its submenus. An empty Menu cell means the cvar is set from the console or config files only.

**Origin** says where the cvar first appeared. Quake and GLQuake were checked against the released WINQUAKE.EXE 1.09 and GLQUAKE.EXE, because id's 1999 source release has a few cvars that no released build had. The other ports were checked by their source:

| Origin | Meaning | Cvars |
|---|---|---|
| Quake | id Software's WinQuake, as released | 123 |
| GLQuake | id's GLQuake as released, not WinQuake | 2 |
| QuakeWorld | id's QuakeWorld; id's 1999 WinQuake source has them too, but no released Quake or GLQuake build did | 3 |
| QuakeSpasm | QuakeSpasm, including what it took from FitzQuake; Ironwail has these too | 36 |
| QSS, Ironwail | QuakeSpasm-Spiked and Ironwail | 2 |
| Ironwail | Ironwail only | 15 |
| Qrusty | none of WinQuake, QuakeSpasm 0.97, QuakeSpasm-Spiked, Ironwail 0.8.3 and Mark V | 97 |

Where a cvar from another port works differently or has another default, its description says so.

## Contents

- [Window and resolution](#window-and-resolution)
- [View and field of view](#view-and-field-of-view)
- [HUD, menus and console](#hud-menus-and-console)
- [Custom HUDs (CSQC)](#custom-huds-csqc)
- [Layers and palettes](#layers-and-palettes)
- [Textures and translucency](#textures-and-translucency)
- [Lighting](#lighting)
- [Fog](#fog)
- [Sky](#sky)
- [Liquids](#liquids)
- [Particles](#particles)
- [Interpolation](#interpolation)
- [Performance](#performance)
- [Debugging and cheats](#debugging-and-cheats)
- [Sound and music](#sound-and-music)
- [Mouse and keyboard](#mouse-and-keyboard)
- [Gamepad](#gamepad)
- [Saves and startup](#saves-and-startup)
- [Game rules](#game-rules)
- [Server and physics](#server-and-physics)
- [Network and player](#network-and-player)
- [QuakeC and engine state](#quakec-and-engine-state)

## Window and resolution

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `vid_cwidth` | `0` | yes | Display → Custom Width | Qrusty | Width of the last custom mode set from the Display menu or with `vid_setmode`. Read from config.cfg at startup; ignored when it isn't a valid size, which is how Video Options' D key hands startup back to `_vid_default_mode_win`. |
| `vid_cheight` | `0` | yes | Display → Custom Height | Qrusty | Height of the last custom mode, like `vid_cwidth`. |
| `vid_cwmode` | `0` | yes | Display → Window Mode | Qrusty | Window mode of the last custom mode: 0 windowed, 1 exclusive fullscreen, 2 borderless. Also set by `vid_fullscreen`. |
| `_vid_default_mode_win` | `3` | yes | Options → Video Options (D key) | Quake | The classic mode to start in: 0-2 are 320x240, 640x480 and 800x600 windowed, 3-8 are 320x200, 320x240, 640x350, 640x400, 640x480 and 800x600 borderless fullscreen. Used only when `vid_cwidth` and `vid_cheight` don't give a valid size and no size or window option is on the command line. |
| `vid_mode` | `0` | read-only | Options → Video Options | Quake | The classic mode number of the current mode, or -1 for any other size. Read-only here; in WinQuake it set the mode. |
| `r_renderscale` | `1` | yes |  | Qrusty | Shows the picture this many times larger than it is drawn: `r_renderscale 2` with `vid_setmode 320 240 1` draws 320x240 on a 640x480 fullscreen mode. Whole numbers from 1. |
| `aspectr` | `0` | yes | Display → Aspect Ratio (A for auto) | Qrusty | Shape of the picture on the screen, width divided by height, e.g. 1.33 to show 320x200 or 640x400 as 4:3 with tall pixels. 0 means the resolution's own shape (square pixels) and is replaced by that value. Black bars fill the rest of the window. |
| `aspectr_lock` | `0` | yes | Display → Lock Aspect | Qrusty | Keeps `aspectr` when the resolution changes. Off, a new resolution goes back to its own shape. |
| `vid_vsync` | `1` | yes |  | QuakeSpasm | DOS builds only. 1 waits for the vertical retrace on page flips, 0 draws straight to the visible page. Takes effect at the next start, or at this one with `+vid_vsync` on the command line. Other builds have no such cvar. |
| `_windowed_mouse` | `0` | yes | Options → Use Mouse (windowed only) | Quake | Captures the mouse for looking around in a window. Fullscreen always captures it. |
| `realwidth` | `0` | no |  | Qrusty | Internal: the window's width in pixels, kept up to date by the engine. |
| `realheight` | `0` | no |  | Qrusty | Internal: the window's height in pixels, kept up to date by the engine. |
| `host_maxfps` | `72` | yes | Display → FPS Limit | QuakeSpasm | Frame rate cap, 0 for none (the menu's highest step is 99999). Menus and the console with no game running stay at 60 or below. Above 72 the game itself still advances in whole 1/72 s ticks, only the picture is drawn more often; QuakeSpasm runs the game every frame, Ironwail runs it at most 72 times a second but in uneven steps. |
| `scr_showfps` | `0` | yes | Display → FPS Counter | QuakeSpasm | Frame rate in the top right corner, updated every 3/4 s. A negative value shows the frame time in milliseconds instead. |

## View and field of view

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `fov` | `90` | yes | Display → Field Of View | Quake | Horizontal field of view in degrees, 10 to 170. How it fits the screen depends on `r_fovmode`. |
| `r_fovmode` | `0` | yes | Display → Vertical FOV | Qrusty | 0 Classic: `fov` spans the screen's width as in the original, so a wider screen sees less vertically. 1 Modern: `fov` is for a 4:3 screen and gets wider on wider screens, like other modern ports. 2 Manual: as Classic, with the vertical view scaled by `yaspectscale`. |
| `yaspectscale` | `1` | yes | Display → Vertical FOV: Manual (console only) | Qrusty | Vertical scale of the view for `r_fovmode 2`; larger values show less vertically. On the Field Of View line the menu shows the `fov` that gives the same view in other modern ports. |
| `zoom_fov` | `10` | yes |  | Ironwail | Field of view of the zoom, 10 to 170, fitted to the screen like `fov`. `togglezoom` (F11 by default), `+zoom` and `-zoom` go from `fov` to it and back without changing `fov`, and turning slows down by as much as the view narrows. The `zoom_in` and `zoom_out` aliases from id's default.cfg, which many mods copy, run `togglezoom`, so zooming leaves `fov` and `sensitivity` as they were. Ironwail defaults to 30; 10 is as far as the original zoom went. |
| `zoom_speed` | `18` | yes |  | Ironwail | Speed of the zoom in whole zooms per second, eased at both ends; 0 or less is instant. 18 takes as long as the original zoom, four frames at 72 fps; Ironwail defaults to 8. |
| `viewsize` | `100` | yes | Options → Screen size | Quake | Size of the 3D view, 30 to 120. 110 hides the inventory row of the status bar and 120 the whole status bar with Classic and some custom CSQC HUDs. |
| `cl_gun_fovscale` | `1` | yes |  | QuakeSpasm | How much the weapon model is corrected for a field of view above 90, zoomed or not, so it doesn't stretch, from 0 (not at all) to 1. |
| `v_oldviewmodelpos` | `0` | yes |  | Qrusty | Always nudges the weapon up by `viewsize` as WinQuake did. Off, that only happens with the Classic HUD and no custom HUD. |
| `v_gunkick` | `1` | yes | Graphics → Interpolation → Recoil (on is 2) | QuakeSpasm | Weapon recoil kick: 0 none, 1 the original instant kick, 2 smooth. |
| `cl_bob` | `0.02` | no |  | Quake | View bobbing while moving. |
| `cl_bobcycle` | `0.6` | no |  | Quake | Duration of a bob cycle in seconds. |
| `cl_bobup` | `0.5` | no |  | Quake | Fraction of the bob cycle spent going up. |
| `cl_rollangle` | `2.0` | no |  | Quake | View roll when strafing, in degrees. |
| `cl_rollspeed` | `200` | no |  | Quake | Strafe speed that gives the full roll. |
| `v_kickpitch` | `0.6` | no |  | Quake | View pitch kick when taking damage. |
| `v_kickroll` | `0.6` | no |  | Quake | View roll kick when taking damage. |
| `v_kicktime` | `0.5` | no |  | Quake | Duration of the damage kick in seconds. |
| `v_idlescale` | `0` | no |  | Quake | Idle view sway, scaling the `v_i*_cycle` and `v_i*_level` cvars below. |
| `v_ipitch_cycle` | `1` | no |  | Quake | Idle sway pitch speed. |
| `v_ipitch_level` | `0.3` | no |  | Quake | Idle sway pitch amount. |
| `v_iroll_cycle` | `0.5` | no |  | Quake | Idle sway roll speed. |
| `v_iroll_level` | `0.1` | no |  | Quake | Idle sway roll amount. |
| `v_iyaw_cycle` | `2` | no |  | Quake | Idle sway yaw speed. |
| `v_iyaw_level` | `0.3` | no |  | Quake | Idle sway yaw amount. |
| `v_centermove` | `0.15` | no |  | Quake | Distance moved before `lookspring` recenters the view. |
| `v_centerspeed` | `500` | no |  | Quake | Speed of view recentering. |
| `cl_maxpitch` | `90` | yes |  | QuakeSpasm | Highest downward look angle. WinQuake had a fixed 80. |
| `cl_minpitch` | `-90` | yes |  | QuakeSpasm | Highest upward look angle, negative. WinQuake had a fixed -70. |
| `chase_active` | `0` | no |  | Quake | Third-person chase camera. |
| `chase_back` | `100` | no |  | Quake | Chase camera distance behind the player. |
| `chase_right` | `0` | no |  | Quake | Chase camera sideways offset. |
| `chase_up` | `16` | no |  | Quake | Chase camera height. |
| `scr_ofsx` | `0` | no |  | Quake | Moves the view forward, for debugging. |
| `scr_ofsy` | `0` | no |  | Quake | Moves the view sideways, for debugging. |
| `scr_ofsz` | `0` | no |  | Quake | Moves the view up, for debugging. |

## HUD, menus and console

The layer each UI element is drawn on is under [Layers and palettes](#layers-and-palettes).

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `hudstyle` | `0` | yes | Display → HUD Style | Ironwail | 0 Classic, 1 Modern 1, 2 Modern 2, 3 QuakeWorld, 4 Arcade, 5-7 Minimalist 1-3, 8 Classic without background, 9 EZQuake. 0-3 match Ironwail, whose default is 2; 4-9 are Qrusty's own. |
| `crosshair` | `0` | yes | Display → Crosshair | Quake | Draws a crosshair, the `cl_crosschar` character. |
| `cl_crosschar` | `43` | yes | Display → Crosshair | Qrusty | Character of the crosshair from the console font, as a number: 43 is `+`. The menu cycles through `+`, 5, `*`, `x` and `o`. |
| `cl_crossx` | `0` | yes |  | QuakeWorld | Moves the crosshair right, in pixels. |
| `cl_crossy` | `0` | yes |  | QuakeWorld | Moves the crosshair down, in pixels. |
| `scr_sidescore` | `1` | yes |  | Qrusty | Shows the deathmatch scores on the side of the screen at all times, not only while the scoreboard key is held. |
| `scr_showspeed` | `0` | yes |  | Ironwail | Shows your horizontal speed under the crosshair: the highest of each 1/20 s. |
| `scr_showspeed_ofs` | `0` | yes |  | Ironwail | Moves the `scr_showspeed` number down, in UI pixels. |
| `scr_uiscale` | `1` | yes | Display → UI Scale | Qrusty | Size of the menus, HUD and console, in whole multiples of 320x200 up to what fits the screen. Set to the largest that fits whenever the resolution changes, unless `scr_lockuiscale` is on. |
| `scr_lockuiscale` | `0` | yes | Display → Lock UI Scale | Qrusty | Keeps your `scr_uiscale` across resolution changes and restarts, as long as it still fits. |
| `scr_uixscale` | `1` | yes | Display → UI Width Ratio (D for 1, S for 0.75) | Qrusty | Squeezes the UI and status bar layers horizontally, from 0 to 1; 0.75 gives a 320x200 UI the proportions it had on a 4:3 screen. 0 counts as 1. |
| `scr_uiyscale` | `1` | yes |  | Qrusty | Vertical counterpart of `scr_uixscale`. |
| `scr_centermenus` | `0` | yes | Modern → Center Menus | Qrusty | Draws the menus and intermission screens in the middle of the screen instead of at the top. |
| `scr_menubgstyle` | `1` | yes | Graphics → Misc → Menu BG Style | Ironwail | Background behind the menus: 0 WinQuake's dither, 1 DOS Quake's brown fade, 2 dark, 3 none. Same name as Ironwail's, different values: there -1 is automatic, 0 GLQuake, 1 WinQuake, 2 WinQuake scaled, 3 DOS. |
| `scr_saturntext` | `0` | yes | Graphics → Misc → Popup Style | Qrusty | Sega Saturn-style animated text for centerprints and notifications. |
| `con_notifycenter` | `0` | yes | Modern → Notifications | Ironwail | Centers the notification lines (pickups, deaths) at the top of the screen, like on Sega Saturn. |
| `con_notifytime` | `3` | no |  | Quake | Seconds a notification line stays on screen. |
| `con_logcenterprint` | `1` | yes |  | QuakeSpasm | Copies centerprint messages to the console: 0 never, 1 except in deathmatch, 2 always. |
| `scr_centertime` | `2` | no |  | Quake | Seconds a centerprint stays on screen. |
| `scr_printspeed` | `8` | no |  | Quake | Characters per second for the end-of-episode text. |
| `scr_conspeed` | `300` | no |  | Quake | Console slide speed. QuakeSpasm's default is 500, Ironwail's 2000. |
| `showpause` | `1` | no |  | Quake | Shows the pause picture while paused. |
| `showturtle` | `0` | no |  | Quake | Shows a turtle icon when the frame rate drops below 10. |
| `showram` | `1` | no |  | Quake | Shows a RAM icon when the surface cache is too small for the view. |
| `newoptions` | `1` | yes | Modern → This Menu | Qrusty | 0 hides the Modern Options entry, for a stock Options menu. `newoptions 1` in the console brings it back. |
| `exitstyle` | `0` | yes | Modern → Exit Style | Qrusty | 0 DOS: the quit question, then DOS Quake's text-mode exit screen. 1 Win: WinQuake's credits box as the quit question, no exit screen. 2 Quick: quitting from the menu or with F10 exits at once. |
| `ui_mouse` | `0` | yes | Modern → UI Mouse | Ironwail | Mouse in the menus: left button for Enter, right for Escape, wheel to change values. Ironwail's default is 1. |
| `ui_mouse_sound` | `0` | yes | Modern → UI Mouse (Loud) | Ironwail | Plays the menu sound when the mouse moves the cursor. |

## Custom HUDs (CSQC)

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `cl_nocsqc` | `0` | yes | Custom HUD → Allow Custom HUD | QSS, Ironwail | 1 ignores a mod's csprogs.dat and uses the built-in HUD. Takes effect when the map is reloaded. |
| `scr_sbaralpha` | `1` | yes | Custom HUD → HUD Alpha | QuakeSpasm | Not used by the engine: custom HUDs read it as their translucency. In QuakeSpasm and Ironwail it is also the classic status bar's, with a default of 0.75. |
| `scr_sbarscale` | `2` | yes | Custom HUD → HUD Scale 1 | QuakeSpasm | Not used by the engine: custom HUDs read it and decide what it means. In QuakeSpasm and Ironwail it scales the built-in status bar too, with a default of 1. |
| `scr_qchudscale` | `1` | yes | Custom HUD → HUD Scale 2 | Qrusty | Scales everything a custom HUD draws, the same way in every mod. |
| `pr_checkextension` | `1` | yes |  | QSS, Ironwail | Lets QuakeC use engine extensions. 0 turns them off, and custom HUDs with them. |

## Layers and palettes

Each part of the UI is drawn on one of four layers. **0**: the world's layer, in the world palette, never stretched. **1**: the standard palette, never stretched, and never changed by screen flashes, gamma or the Palette menu, so text on it stays readable when a mod darkens the screen. **2**: the UI palette, which is the world palette unless `uipal` sets one, stretched by `scr_uixscale` and `scr_uiyscale`. **3**: like 2, but merged into the world's layer in the nearest world palette colors, under layers 1 and 2. `worldpal` sets the palette of layers 0, 2 and 3, and `uipal` that of layers 2 and 3; a mod or map can set the world palette too.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `lyr_main` | `0` | yes | Graphics → Layers → World (shown, not changeable) | Qrusty | Layer of the 3D view. Leave it at 0. |
| `lyr_sbar` | `3` | yes | Graphics → Layers → Status Bar | Qrusty | Layer of the status bar and HUD. |
| `lyr_menu` | `2` | yes | Graphics → Layers → Menu | Qrusty | Layer of the menus. |
| `lyr_centerprint` | `1` | yes | Graphics → Layers → Centerprints | Qrusty | Layer of centerprint messages. |
| `lyr_console` | `2` | yes | Graphics → Layers → Console | Qrusty | Layer of the console. |
| `lyr_notify` | `2` | yes | Graphics → Layers → Notifications | Qrusty | Layer of the notification lines. |
| `lyr_crosshair` | `3` | yes | Graphics → Layers → Crosshair | Qrusty | Layer of the crosshair, the `scr_showspeed` number and the keys typed of a `bind #keys` sequence. |
| `gamma` | `1` | yes | Options → Brightness, Palette → Gamma | Quake | Gamma of the palette, lower is brighter. The Options slider goes from 1 to 0.5 as in the original, the Palette menu from 0 to 2. |
| `v_brightness` | `0` | yes | Palette → Brightness | Qrusty | Adds up to 32 to every color channel, from -1 to 1. |
| `v_contrast` | `1` | yes | Palette → Contrast | Qrusty | Contrast, 0 to 2. |
| `v_saturation` | `1` | yes | Palette → Saturation | Qrusty | Saturation, 0 to 2. |
| `v_vibrance` | `0` | yes | Palette → Vibrance | Qrusty | Saturates dull colors more than vivid ones, -1 to 1. |
| `v_hue` | `0` | yes | Palette → Hue Shift | Qrusty | Rotates every hue, -1 to 1 for -180 to 180 degrees. |
| `v_redlevel` | `1` | yes | Palette → Red Level | Qrusty | Red level, 0 to 2. |
| `v_greenlevel` | `1` | yes | Palette → Green Level | Qrusty | Green level, 0 to 2. |
| `v_bluelevel` | `1` | yes | Palette → Blue Level | Qrusty | Blue level, 0 to 2. |
| `gl_cshiftpercent` | `100` | yes |  | QuakeWorld | Strength of all screen flashes, 0 to 100. |
| `gl_cshiftpercent_contents` | `100` | yes |  | QuakeSpasm | Strength of the underwater, slime and lava tint, 0 to 100. |
| `gl_cshiftpercent_damage` | `100` | yes |  | QuakeSpasm | Strength of the damage flash, 0 to 100. |
| `gl_cshiftpercent_bonus` | `100` | yes |  | QuakeSpasm | Strength of the item pickup flash, 0 to 100. |
| `gl_cshiftpercent_powerup` | `100` | yes |  | QuakeSpasm | Strength of the powerup tint, 0 to 100. |

## Textures and translucency

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_mipscale` | `1` | yes | Graphics → Misc → Mipmap Distance | Qrusty | Distance at which textures switch to lower detail; higher keeps full detail farther away. The Fancy preset sets 3. Works the opposite way to `d_mipscale`. |
| `r_cutoutmipscale` | `2` | yes |  | Qrusty | Extra `r_mipscale` factor for cutout textures (fences, grates, foliage), so they don't turn to mush as soon as solid walls. |
| `d_mipscale` | `1` | no |  | Quake | WinQuake's mip distance scale; higher switches to lower detail sooner. |
| `d_mipcap` | `0` | no |  | Quake | Most detailed mip level allowed, 0 (full) to 3. |
| `r_rebuildmips` | `2` | yes | Graphics → Misc → Rebuild Mipmaps | Qrusty | Rebuilds texture mipmaps from the full-size texture when a map loads: 0 never, 1 all of them, 2 Auto, only those that need it (cutouts, fullbright colors only in the mips, empty mips). Fixes stray bright red pixels in the distance and pink around cutouts. |
| `r_dithertex` | `0` | yes | Graphics → Misc → Textures | Qrusty | Unreal-style dithered texture filtering: smoother textures up close that keep the pixel look. On walls and floors it applies at full detail only, where it shows; models and skyboxes get it at any distance. |
| `r_alphastyle` | `0` | yes | Graphics → Misc → Alpha Style | Qrusty | How translucency is drawn: 0 Mix blends colors through a mixing table, 1 Dither draws a share of the pixels. |
| `r_entalpha` | `1` | yes | (presets) | Qrusty | Draws entities (models, the weapon and brush entities) translucent when a mod or map gives them an alpha, and leaves out those at the lowest step, which are invisible. The Classic preset turns it off, which draws them all opaque. |

## Lighting

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_rgblighting` | `1` | yes | Graphics → Lighting → Color | Qrusty | Colored lighting from .lit files. |
| `r_litwater` | `1` | yes | Graphics → Lighting → Lit Water | QuakeSpasm | Lightmaps on liquids, on maps compiled with them. Saved here, unlike in QuakeSpasm and Ironwail. |
| `r_labmixpal` | `1` | yes | Graphics → Lighting → Color Space | Qrusty | How mixed colors (colored light, translucency, fog) are matched to the palette: 1 by LAB color distance, 0 by RGB. |
| `r_flatlightstyles` | `0` | yes |  | QuakeSpasm | Animated lights: 0 animate, 1 hold at their average brightness, 2 at their peak. |
| `r_lerplightstyles` | `0` | yes | Graphics → Interpolation → Lights | Ironwail | Smooth light animations: 0 off, 1 smooth gradual changes but keep flickers sharp, 2 smooth every change. Ironwail's default is 1. |
| `r_fullbright_list` | (list) | no |  | Qrusty | Comma-separated models drawn at full brightness. The default: spike.mdl, s_spike.mdl, missile.mdl, k_spike.mdl, proj_balllava.mdl, flame2.mdl, flame.mdl, bolt1.mdl, bolt2.mdl, bolt3.mdl and laser.mdl in progs/. |
| `r_ambient` | `0` | no |  | Quake | Minimum light level. A cheat: forced to 0 in multiplayer. |
| `r_fullbright` | `0` | no |  | Quake | Draws the world without lightmaps. A cheat: forced to 0 in multiplayer. |

## Fog

Fog follows Ironwail's curve and is set by the map or the `fog` command.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_nofog` | `0` | yes | Graphics → Fog → Enabled | Qrusty | Turns fog off. |
| `r_fogbrightness` | `1` | yes | Graphics → Fog → Brightness | Qrusty | Multiplies the fog color. |
| `r_fogdepthcorrection` | `1` | yes | Graphics → Fog → Distance | Qrusty | How fog distance is measured: 1 Radial, from the eye, so turning doesn't move the fog (as in Ironwail); 0 Planar, along the view direction (as in QuakeSpasm). |
| `r_fogdither` | `1` | yes | Graphics → Fog → Dither | Qrusty | Dithers between two palette colors for smooth fades. 0 uses the one nearest color. Engoo has a cvar of this name with a similar purpose. |
| `r_lockfog` | `0` | yes | Graphics → Fog → Set By Map (off is 1) | Qrusty | Uses `r_lockfogd`, `r_lockfogr`, `r_lockfogg` and `r_lockfogb` instead of the map's fog. |
| `r_lockfogd` | `0` | yes | Graphics → Fog → Density | Qrusty | Fog density with `r_lockfog 1`. |
| `r_lockfogr` | `0` | yes | Graphics → Fog → Red | Qrusty | Fog red, 0 to 1, with `r_lockfog 1`. |
| `r_lockfogg` | `0` | yes | Graphics → Fog → Green | Qrusty | Fog green, 0 to 1, with `r_lockfog 1`. |
| `r_lockfogb` | `0` | yes | Graphics → Fog → Blue | Qrusty | Fog blue, 0 to 1, with `r_lockfog 1`. |

## Sky

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_enableskybox` | `1` | yes | Graphics → Sky → Enabled | Qrusty | Loads skyboxes. Takes effect the next time one loads, with a new map or the `sky` command. |
| `r_skyfog` | `0.5` | no | Graphics → Sky → Sky Fog | QuakeSpasm | How much the fog covers the sky, 0 to 1. Reset to the default on every map load, as in Ironwail, then the map's "skyfog" key applies. |
| `r_skynoise` | `1` | yes | Graphics → Sky → Sky Dither | Qrusty | Dither strength when a skybox is converted to the palette, 0 to 1. Applies to skyboxes loaded after the change. |
| `r_skysmooth` | `0` | yes | Graphics → Sky → Smooth Anim | Qrusty | Classic scrolling skies move smoothly instead of a texel at a time. |

## Liquids

Translucency needs a map compiled for it, or `r_novis 1`.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_wateralpha` | `1` | yes | Graphics → Liquids → Water Alpha | GLQuake | Opacity of water, 0 to 1. A map's "wateralpha" key replaces it when the map loads, until you change it. |
| `r_slimealpha` | `1` | yes | Graphics → Liquids → Slime Alpha | QuakeSpasm | Opacity of slime; 0 uses the water's. QuakeSpasm's default is 0. |
| `r_lavaalpha` | `1` | yes | Graphics → Liquids → Lava Alpha | QuakeSpasm | Opacity of lava; 0 uses the water's. QuakeSpasm's default is 0. |
| `r_telealpha` | `1` | yes | Graphics → Liquids → Tele Alpha | QuakeSpasm | Opacity of teleporters; 0 uses the water's. QuakeSpasm's default is 0. |
| `r_novis` | `0` | yes | Graphics → Liquids → No VIS | GLQuake | Ignores the map's visibility data and considers everything, which allows translucent liquids on any map. Slower. |
| `r_hlwater` | `0` | yes | Graphics → Liquids → Style | Qrusty | Half-Life-style water warping instead of Quake's. |
| `r_hlwaterquality` | `0` | yes | Graphics → Liquids → Quality | Qrusty | Low (0) or high (1) quality for `r_hlwater`. |
| `r_hlripplescale` | `1` | yes | Graphics → Liquids → Ripple Scale | Qrusty | Ripple strength for `r_hlwater`. |
| `r_hlwavescale` | `1` | yes | Graphics → Liquids → Wave Scale | Qrusty | Wave size for `r_hlwater`. |
| `r_waterwarp` | `1` | no |  | Quake | Warps the screen while underwater. |

## Particles

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_particlestyle` | `0` | yes | Graphics → Particles → Shape | Qrusty | 0 square, 1 round. |
| `r_particlescale` | `0` | yes | Graphics → Particles → Scale | Qrusty | Multiplies the particle size. 0 Auto. |
| `r_particlesize` | `0` | yes | Graphics → Particles → Size | Qrusty | Fixed particle size in pixels, before `r_particlescale`. 0 Auto, by distance. |
| `r_particlealpha` | `1` | yes | Graphics → Particles → Alpha | Qrusty | Opacity of particles, 0 to 1. |
| `r_maxparticles` | `2048` | yes |  | Qrusty | Size of the particle pool, 512 to 1048576. A change clears the particles on screen. `-particles <n>` sets it at startup, over the saved value. QSS's FTE particles have their own, `r_part_maxparticles`. |

## Interpolation

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_lerpmodels` | `0` | yes | Graphics → Interpolation → Models | QuakeSpasm | Smooth model animation: 0 off, 1 on except the `r_nolerp_list` models, 2 on for all. QuakeSpasm's and Ironwail's default is 1. |
| `r_lerpmove` | `0` | yes | Graphics → Interpolation → Movement | QuakeSpasm | Smooth movement of monsters and objects that move in steps. QuakeSpasm's and Ironwail's default is 1. |
| `r_nolerp_list` | (list) | no |  | QuakeSpasm | Comma-separated models that `r_lerpmodels 1` leaves unsmoothed. The default is QuakeSpasm's: flame.mdl, flame2.mdl, braztall.mdl, brazshrt.mdl, longtrch.mdl, flame_pyre.mdl, v_saw.mdl, v_xfist.mdl and h2stuff/newfire.mdl in progs/. |
| `cl_nolerp` | `0` | no |  | Quake | Turns off movement interpolation between server updates. |

## Performance

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_threads` | `-1` | yes | Graphics → Performance → Multithreading | Qrusty | Extra rendering threads: -1 Auto finds the fastest count while you play, 0 draws on one core, 1 or more that many threads, up to one per remaining core. The picture is the same with any count. The `timedemo_threads` command measures each count. |
| `r_coarseocclusion` | `2` | yes | Graphics → Performance → World Culling | Qrusty | Skips level geometry hidden behind what is already drawn: 0 Off, 1 On, 2 Auto, only on maps in a format other than the original BSP29. |
| `r_entocclusion` | `2` | yes | Graphics → Performance → Model Culling | Qrusty | Skips models hidden behind walls. Values as `r_coarseocclusion`. |
| `r_bmodelocclusion` | `2` | yes | Graphics → Performance → Brush Culling | Qrusty | Skips moving brushes (doors, lifts) hidden behind walls. Values as `r_coarseocclusion`, and only works while World Culling is active. |

## Debugging and cheats

`r_showtris` turns the three culling cvars off while it is on.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `r_showtris` | `0` | no |  | QuakeSpasm | Wireframe over the view: 1 triangles, 2 face outlines. |
| `r_showtris_color` | `15` | no |  | Qrusty | Palette index of the `r_showtris` lines. |
| `r_drawflat` | `0` | no |  | Quake | Draws each surface in a flat color. A cheat: forced to 0 in multiplayer. |
| `r_draworder` | `0` | no |  | Quake | Reverses the drawing order, to see what's behind walls. Local games only. |
| `r_drawentities` | `1` | no |  | Quake | Draws entities. |
| `r_drawviewmodel` | `1` | no |  | Quake | Draws the weapon. |
| `r_clearcolor` | `2` | no |  | Quake | Palette index of the void outside the map. |
| `r_speeds` | `0` | no |  | Quake | Prints rendering times and counts every frame, culling counts too while World Culling is active. |
| `r_numsurfs` | `0` | no |  | Quake | Prints how many surfaces each frame used. |
| `r_numedges` | `0` | no |  | Quake | Prints how many edges each frame used. |
| `r_reportsurfout` | `0` | no |  | Quake | Reports when surfaces run out. |
| `r_reportedgeout` | `0` | no |  | Quake | Reports when edges run out. |
| `r_aliastransbase` | `200` | no |  | Quake | Distance beyond which unclipped models are drawn with the original's faster, rougher triangle routine. |
| `r_aliastransadj` | `100` | no |  | Quake | How much a model's size adds to `r_aliastransbase`. |
| `host_speeds` | `0` | no |  | Quake | Prints server, client and render times. |
| `developer` | `0` | no |  | Quake | Prints developer messages. |
| `cl_shownet` | `0` | no |  | Quake | Prints the network messages received. |
| `serverprofile` | `0` | no |  | Quake | Prints QuakeC profiling. |

## Sound and music

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `volume` | `0.7` | yes | Options → Sound Volume | Quake | Sound effects volume. |
| `bgmvolume` | `1` | yes | Options → CD Music Volume | Quake | Music volume, for music files here. |
| `sndspeed` | `11025` | yes | Sound → Sample Rate | QuakeSpasm | The output is always 44100 Hz. At 11025 the mix is low-pass filtered to sound like the original; at 44100 it isn't. `-sndspeed` on the command line sets it for that start. |
| `snd_filterquality` | `1` | no |  | QuakeSpasm | Quality of the `sndspeed 11025` filter, 1 to 5. Ironwail's default is 5. |
| `snd_allowpause` | `0` | yes | Sound → Pause Sounds | Qrusty | Silences the world while a local game is paused. |
| `keepmusic` | `0` | yes | Sound → Keep Music | Qrusty | Doesn't restart the music on death or reload when the track stays the same. |
| `ambient_level` | `0.3` | no |  | Quake | Volume of ambient sounds (water, wind). |
| `ambient_fade` | `100` | no |  | Quake | How fast ambient sounds fade. |
| `nosound` | `0` | no |  | Quake | Turns sound off. |
| `snd_show` | `0` | no |  | Quake | Prints the sounds playing. |
| `_snd_mixahead` | `0.1` | yes |  | Quake | Seconds of sound mixed ahead. |
| `loadas8bit` | `0` | no |  | Quake | Loads sounds as 8-bit. Set automatically with a heap under 8 MB. |

## Mouse and keyboard

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `sensitivity` | `3` | yes | Options → Mouse Speed | Quake | Mouse speed; also scales gamepad look. |
| `sensitivityyscale` | `1` | yes | Modern → Y Mouse Speed | Qrusty | Multiplies the vertical look speed of the mouse and gamepad. |
| `m_pitch` | `0.022` | yes | Options → Invert Mouse (negates it) | Quake | Vertical mouse look speed; negative inverts it. |
| `m_yaw` | `0.022` | yes |  | Quake | Horizontal mouse look speed. |
| `m_forward` | `1` | yes |  | Quake | Mouse forward movement speed. |
| `m_side` | `0.8` | yes |  | Quake | Mouse sideways movement speed. |
| `lookspring` | `0` | yes | Options → Lookspring | Quake | Recenters the view when mouse look is released. |
| `lookstrafe` | `0` | yes | Options → Lookstrafe | Quake | Mouse strafes sideways while mouse look is held. |
| `cl_forwardspeed` | `200` | yes | Options → Always Run (sets 400) | Quake | Forward speed. |
| `cl_backspeed` | `200` | yes | Options → Always Run (sets 400) | Quake | Backward speed. |
| `cl_sidespeed` | `350` | no |  | Quake | Sideways speed. |
| `cl_upspeed` | `200` | no |  | Quake | Swimming up and down speed. |
| `cl_movespeedkey` | `2.0` | no |  | Quake | Speed multiplier while running. |
| `cl_yawspeed` | `140` | no |  | Quake | Keyboard turning speed. |
| `cl_pitchspeed` | `150` | no |  | Quake | Keyboard looking up and down speed. |
| `cl_anglespeedkey` | `1.5` | no |  | Quake | Turning speed multiplier while running. |

## Gamepad

Controllers that SDL recognizes are numbered like an Xbox pad on Linux: buttons A B X Y LB RB Back Start Guide L3 R3 from 0, axes LX LY LT RX RY RT from 0. Other devices use their raw numbers. The Gamepad menu shows the sticks, triggers and held buttons live. Triggers act as the keys AUX31 and AUX32.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `joysticknum` | `0` | yes | Gamepad → Device | Qrusty | Which connected controller to use, from 0; -1 turns gamepads off. |
| `jdeadzone` | `8` | yes | Gamepad → Deadzone | Qrusty | Stick deadzone, in axis units out of 32767. |
| `jmovesens` | `3` | yes | Gamepad → Move speed | Qrusty | Movement stick speed, 0.5 to 5 in the menu. |
| `jlooksens` | `3` | yes | Gamepad → Look speed | Qrusty | Look stick speed, 0.5 to 5 in the menu. |
| `jlookexp` | `2` | yes | Gamepad → Look precision | Qrusty | Look stick curve, the power its push is raised to, 1 to 3 in the menu: 1 is linear, higher makes small pushes finer. Full push stays as fast. |
| `jaimslow` | `0.25` | yes | Gamepad → Aim slowdown | Qrusty | How much slower the look stick turns when the crosshair is on a monster or close to it, 0 to 1. 0 is off, 0.25 is a fifth of the speed, for good sticks. Higher values start farther from the monster, and 1 is under a tenth of the speed, for cheap sticks and touch screens. Only in games run locally, like `jaimpull`. |
| `jaimpull` | `0.25` | yes | Gamepad → Aim pull | Qrusty | How strongly the view is pulled to a monster near the crosshair while a stick is held. 0 is off, 0.25 is for good sticks: up to 30 degrees off the crosshair, 10 with only the move stick. At 1, the end of the slider, for touch screens, that's 60 and 30 degrees, and holding fire pulls too with no stick held. It lets go when the look stick is kept pushed away, and never acts on the mouse. |
| `jtriggerthresh` | `-30000` | yes | Gamepad → Trigger threshold | Qrusty | Axis value past which a trigger counts as pressed, -32767 to 32767. |
| `jmoveaxisx` | `0` | yes | Gamepad → Move X axis | Qrusty | Axis for moving sideways, -1 for none. |
| `jmoveaxisy` | `1` | yes | Gamepad → Move Y axis | Qrusty | Axis for moving forward and back, -1 for none. |
| `jlookaxisx` | `3` | yes | Gamepad → Look X axis | Qrusty | Axis for turning, -1 for none. |
| `jlookaxisy` | `4` | yes | Gamepad → Look Y axis | Qrusty | Axis for looking up and down, -1 for none. |
| `jtrigaxis1` | `2` | yes | Gamepad → Trigger 1 axis | Qrusty | Axis of the first trigger, -1 for none. |
| `jtrigaxis2` | `5` | yes | Gamepad → Trigger 2 axis | Qrusty | Axis of the second trigger, -1 for none. |
| `jenterbutton` | `6` | yes | Gamepad → Enter button | Qrusty | Button that acts as the Enter key, -1 for none. |
| `jescapebutton` | `7` | yes | Gamepad → Escape button | Qrusty | Button that acts as the Escape key, -1 for none. |
| `jmenubackbutton` | `1` | yes | Gamepad → Menu Back button | Qrusty | Another button for Escape, but only in menus: its own bind works everywhere else, and it can be bound in the Customize controls menu. -1 for none. |
| `jmenuenterbutton` | `0` | yes | Gamepad → Menu Enter button | Qrusty | The same for Enter. |
| `jturnbutton` | `2` | yes | Gamepad → Turn 180 button | Qrusty | Button that turns around in 0.2 seconds in the game, in place of its bind, -1 for none. For another angle or speed, bind the `turn` command. |

## Saves and startup

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `sv_autosave` | `0` | yes | Modern → Autosave/Load (sets both) | Ironwail | Saves automatically at safe moments, not in the middle of a fight. Ironwail's default is 1. |
| `sv_autoload` | `0` | yes | Modern → Autosave/Load (sets both) | Ironwail | Loads the last save, an autosave or your own, instead of restarting the level: 0 never, 1 asks, 2 loads without asking when you died, 3 always loads without asking. Ironwail's default is 2. |
| `sv_autosave_interval` | `30` | yes | Modern → Save Interval | Ironwail | Roughly the seconds between autosaves. |
| `cl_startdemos` | `1` | yes | Modern → Startup Behavior | QuakeSpasm | Plays the demo loop at startup. |
| `cl_automenu` | `0` | yes | Modern → Startup Behavior | Qrusty | Opens the main menu at startup. The menu sets the pair: Demos is `cl_startdemos 1` and `cl_automenu 0`, Menu is 0 and 1, Console both 0. |
| `cl_minloadtime` | `0` | yes |  | Qrusty | Makes loading a map, save or demo take at least this many seconds, up to 10, as on the PCs of the time. The loading plaque stays on screen, or the full console where WinQuake shows that instead (new game, `map`, the first demo at startup), with the disc icon in the top right corner. Sound effects stop and music keeps playing. Loads that already take longer aren't lengthened, and `timedemo` never waits. The disc is drawn during every load; at 0 most loads are too quick to see it. |

## Game rules

The Multiplayer → New Game menu sets the multiplayer ones. Changing `fraglimit`, `timelimit`, `teamplay` or `noexit` while a server is running tells every player, as in WinQuake.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `skill` | `1` | no | Multiplayer → New Game | Quake | Difficulty, 0 to 3, applied at the next map. |
| `coop` | `0` | no | Multiplayer → New Game | Quake | Cooperative game. |
| `deathmatch` | `0` | no | Multiplayer → New Game | Quake | Deathmatch game. |
| `teamplay` | `0` | no | Multiplayer → New Game | Quake | Teamplay rules. |
| `fraglimit` | `0` | no | Multiplayer → New Game | Quake | Frags to end a match. |
| `timelimit` | `0` | no | Multiplayer → New Game | Quake | Minutes to end a match. |
| `noexit` | `0` | no |  | Quake | Disables level exits in deathmatch. |
| `samelevel` | `0` | no |  | Quake | Stays on the same level after an exit. |
| `nomonsters` | `0` | no |  | Quake | Leaves the monsters out of maps loaded after it is set. WinQuake registered it but never used it. |
| `pausable` | `1` | no |  | Quake | Allows pausing. |
| `campaign` | `0` | no |  | QuakeSpasm | Read by the 2021 rerelease's QuakeC. |
| `horde` | `0` | no |  | QuakeSpasm | Horde mode for the 2021 rerelease's QuakeC. |
| `sv_cheats` | `0` | no |  | QuakeSpasm | Not used by the engine; for mods that check it. |

## Server and physics

Changing `sv_gravity`, `sv_friction` or `sv_maxspeed` while a server is running tells every player, as in WinQuake.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `sv_gravity` | `800` | no |  | Quake | Gravity. |
| `sv_friction` | `4` | no |  | Quake | Ground friction. |
| `edgefriction` | `2` | no |  | Quake | Extra friction near ledges. |
| `sv_stopspeed` | `100` | no |  | Quake | Speed below which friction stops you. |
| `sv_maxspeed` | `320` | no |  | Quake | Top player speed. |
| `sv_accelerate` | `10` | no |  | Quake | Player acceleration. |
| `sv_maxvelocity` | `2000` | no |  | Quake | Top speed of anything. |
| `sv_nostep` | `0` | no |  | Quake | Disables stepping up stairs. |
| `sv_idealpitchscale` | `0.8` | no |  | Quake | How much slopes tilt the view with `lookspring`. |
| `sv_aim` | `1` | no |  | Quake | Autoaim; 1 is off. WinQuake's default was 0.93. |
| `sv_altnoclip` | `1` | yes |  | QuakeSpasm | FitzQuake's `noclip`: flies exactly where you look, up to `sv_maxspeed`, and swim up and down go straight up and down. 0 is the original. |
| `sv_freezenonclients` | `0` | no |  | QuakeSpasm | Freezes everything but the players, for debugging. |
| `sv_gameplayfix_elevators` | `2` | yes |  | Ironwail | Nudges entities that a lift is blocked by while they stand on it: 0 never, 1 players only, 2 all. |
| `sv_gameplayfix_fallthrough` | `1` | yes |  | Qrusty | Entities that overlap a door, a train or a monster still stop at floors and walls. 0 keeps the original, where items crushed by a door can fall out of the level and monsters that spawn inside each other can fly through walls. |
| `sv_gameplayfix_random` | `1` | yes |  | Ironwail | QuakeC `random()` never returns exactly 0 or 1. 0 keeps the original, where it can. |
| `max_edicts` | `16384` | no |  | QuakeSpasm | Entity limit, 256 to 32000, applied at the next map. QuakeSpasm's default is 8192. |
| `host_framerate` | `0` | no |  | Quake | Fixed time step per frame, for recording and debugging. |
| `host_timescale` | `0` | no |  | QuakeSpasm | Game speed multiplier, 0 for normal. |
| `sys_ticrate` | `0.05` | no |  | Quake | Frame time of a dedicated server. |
| `external_ents` | `1` | yes |  | QuakeSpasm | Loads a map's entities from `maps/<mapname>.ent` when there is one. |
| `external_vis` | `1` | yes |  | QuakeSpasm | Loads visibility data from a .vis file for original-format maps, e.g. to allow translucent water. |
| `precache` | `1` | no |  | Quake | Precaches sounds at map load. |

## Network and player

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `_cl_name` | `player` | yes | Multiplayer → Setup → Your name | Quake | Player name, set with the `name` command. |
| `_cl_color` | `0` | yes | Multiplayer → Setup → Shirt color, Pants color | Quake | Player colors, set with the `color` command. |
| `hostname` | `UNNAMED` | no | Multiplayer → Setup → Hostname | Quake | Server name. |
| `net_messagetimeout` | `300` | no |  | Quake | Seconds without messages before a connection is dropped. |

## QuakeC and engine state

Set by the engine or kept for QuakeC; there is rarely a reason to change them.

| Cvar | Default | Saved | Menu | Origin | Description |
|---|---|---|---|---|---|
| `registered` | `1` | no |  | Quake | Whether the registered game was found; set by the engine. |
| `cmdline` | (empty) | read-only |  | Quake | The command line, read-only. |
| `temp1` | `0` | no |  | Quake | Free for QuakeC. |
| `scratch1` | `0` | no |  | Quake | Free for QuakeC. |
| `scratch2` | `0` | no |  | Quake | Free for QuakeC. |
| `scratch3` | `0` | no |  | Quake | Free for QuakeC. |
| `scratch4` | `0` | no |  | Quake | Free for QuakeC. |
| `saved1` | `0` | yes |  | Quake | Free for QuakeC, saved to config.cfg. |
| `saved2` | `0` | yes |  | Quake | Free for QuakeC, saved to config.cfg. |
| `saved3` | `0` | yes |  | Quake | Free for QuakeC, saved to config.cfg. |
| `saved4` | `0` | yes |  | Quake | Free for QuakeC, saved to config.cfg. |
| `gamecfg` | `0` | no |  | Quake | Free for QuakeC. |
| `savedgamecfg` | `0` | yes |  | Quake | Free for QuakeC, saved to config.cfg. |
