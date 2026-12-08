# Showcase

A local web page to generate and look at terrain: a world map first, then windows picked on it. English and Chinese (button at the top left, or `?lang=en` / `?lang=zh`). · 本地网页：先生成世界地图，再在图上选窗口生成局部地图。界面有中英两种语言（左上角按钮，或 `?lang=zh`）。

## Start

From the repository root:

```sh
python -m pip install -r requirements.txt -r showcase/requirements.txt
python showcase/server.py
```

The page opens at http://127.0.0.1:8770/. Options:

- `--port 9000`: another port;
- `--host 0.0.0.0`: let other machines on the LAN open `http://<this machine>:8770/`;
- `--out D:/maps`: where the results go (default `showcase-output/` in the repository root);
- `--no-browser`: do not open a browser.

One job runs at a time. Jobs and their pictures stay on disk, and "Recent" reopens them after a restart. `?job=<job id>&view=soft|plain|3d` opens one picture directly.

## Use

1. **World map.** Set the seed, the land fraction band and the detail level, then "Generate world map".
   - Full (the default): land, sea, coarse mountain heights on 20 km cells and the planning-layer climate, about 4–5 minutes. Most of the time goes into the plate network of the whole 10,000 km frame. Click on a mountain belt for a window with relief.
   - Quick: land and sea only on 50 km cells, under a minute. Good for choosing a seed and a land fraction, not for choosing a window.
2. **Window.** Click on the world map to pick the centre, choose 300, 600 or 1,000 km, then "Generate window" (600 km: about 2–3 minutes with the picture). A window uses the plate parameters and the land band of its world map, so it shows the same coast and mountain belts.
3. **Views.** Styled, plain (the hillshade of `--png`) or 3-D. In 3-D: drag to rotate, wheel to zoom, right-drag to pan; the slider sets the vertical exaggeration.

## Parameters

Defined in `params.json`. Each default equals the generator's current constant, and with every parameter at its default the output is byte for byte the output of the plain command (`python -m terrain_pipeline.world_map` / `mountain_region`).

- **World and plates**: plate size, plate boundary warp. They act on the world map and on windows.
- **Erosion and landforms**: tectonic uplift, erosion time, angle of repose, erosional rebound, lowland roughness, simulation steps, rain-driven erosion. Windows only.
- **Display**: season. Picture only.

`flash_runner.py` applies the parameters by overriding module constants inside the generator process, at import time, so worker processes get them too. The generator code is not changed. Values outside the ranges in `params.json` are refused.

## What the pictures show

- **World map** (`render/style_world_satellite.py`): the coast at 5 km with the same coast rule the windows use; land colours from the planning-layer climate (aridity and temperature, with a lapse correction); the about 10 largest river systems, routed on the 20 km heights with discharge from the climate runoff and smoothed for drawing. Relief texture finer than 20 km and the patchiness of the land cover are decoration.
- **Window** (`render/render_region.py`, `render/soft_paint.py`, `render/vegetation.py`): ground colour, forest, snow and glaciers from a declared display climate (lapse rate, distance to the sea, orographic precipitation) mapped to biomes; rivers above 300 km² of catchment with widths from the channel width law on mean discharge (×2 for the map); lakes fill each closed basin up to 5% of its catchment area. The picture covers exactly the window, north up, and is also the 3-D texture.

All of this is display only. The `.npz` files are never written by the renderers.

## Known limits

- Each window is solved on its own, so neighbouring windows do not join seamlessly, and a window can differ from the world map in the details.
- The world map heights are the coarse target surface (20 km cells), not final elevations.
- `lake_id` in a window marks closed basins left after breach repair, not water. The picture fills only part of each basin (`render_region.py --lakes all` fills all of them).
- After changing the plate size, the land fraction stays in its band but the continent outlines stay the same: a separate field decides land and sea; plates decide where the mountains are.
