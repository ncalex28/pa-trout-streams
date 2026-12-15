# Pennsylvania trout streams

An interactive map and table of every Pennsylvania Fish & Boat Commission (PFBC) trout-stream section, with the public land each one runs through.

**Live site:** https://ncalex28.github.io/pa-trout-streams/

- Enter a ZIP code to measure straight-line distance from home and filter by radius.
- Colour sections by wild trout species (brook, rainbow, brown), designation, regulation, distance, public frontage, length or watershed.
- Switch between dots and the streams' actual courses. Select a dot to see its section drawn on the map.
- State Forests, State Game Lands, State Parks and local parks are shaded, and each section lists the public land it crosses.

Always check the current [PFBC fishing regulations](https://www.pa.gov/agencies/fishandboat/fishing/fishing-regulations) before you go.

## What's here

| Path | What it is |
|---|---|
| `map/` | The website: `index.html` plus its data files. GitHub Pages serves this folder. |
| `build_map_data.py` | Rebuilds the files in `map/` from the PFBC GeoJSON exports. |
| `PA ArcGIS Map Layers/` | The PFBC trout and land layers exported as CSV. |

## Rebuilding the data

1. Export the layers from the PFBC ArcGIS map as GeoJSON into `PA ArcGIS Map Layers GeoJSON/` (not in the repo: about 130 MB).
2. Run `python build_map_data.py`. This writes `map/data.json`, `map/lines.json` and `map/lands.json`.
3. To also rebuild the ZIP list and base map, pass a folder holding the Census ZCTA gazetteer (`zcta/2023_Gaz_zcta_national.txt`), the plotly county GeoJSON (`counties.json`) and the Natural Earth rivers and places files: `python build_map_data.py path/to/downloads`.
4. Commit and push; the site redeploys automatically.

To preview locally: `python -m http.server 8765 --directory map`, then open http://localhost:8765.

## Notes on the data

- Species is recorded only for Class A wild-trout sections.
- Public frontage comes from PFBC's percent-public-land figure where it exists; elsewhere it is estimated (≈) from the mapped public lands.
- State Forest outlines were converted from DCNR's projected coordinates (fitted Lambert Conformal Conic) and are accurate to roughly 10–20 m.
- Base map: US Census county outlines and ZIP centroids; Natural Earth rivers and towns.
