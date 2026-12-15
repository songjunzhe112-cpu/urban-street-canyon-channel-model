# Geometry map-based channel model for urban street canyons

MATLAB implementation of the proposed site-specific path-loss model for 5.8 GHz vehicular links. The LOS and NLOS batch kernels are extracted from the source snapshots associated with the manuscript's frozen Figure 6 revision. `PROVENANCE.json` records source and export hashes. The release replaces the interactive entry points with configuration-based calls and supplies a synthetic example. The original numerical routines are retained.

## Run the example

From the repository root in MATLAB:

```matlab
addpath('matlab')
results = demo_street_canyon();
```

The example generates one synthetic building and evaluates three LOS links and three blocked NLOS links. It checks the blockage flags, the NLOS branch label and finite predicted losses. It requires no field data, map download, Sionna installation or manual point selection.

## Run with your own scene

For in-memory runs, pass `config.tx` (one row of three coordinates), `config.rx` (one row per receiver) and `config.mesh` to `LOS_of_Auto_obj_to_pl_4` or `Copy_of_Auto_obj_to_pl_4`. Use the same local metric frame for coordinates and mesh, with height in column 3. The synthetic example constructs the expected mesh fields, including 1-based triangle and building indices and candidate roof vertices.

The batch entry point also accepts scene files:

```matlab
results = run_paper_routes('my_inputs', 'my_results', 1.8);
```

- `user_annotated_routes.csv` must contain `route,rx_index,tx_x,tx_y,rx_x,rx_y`. Supply routes named `LOS` and `NLOS`, with one fixed transmitter and consecutive receiver indices starting at 1 per route. The third function argument sets the common antenna height in metres.
- Supply `paper_buildings_LOS.json` and `paper_buildings_NLOS.json`, each an array of objects with `building` and `face_count` fields.
- Supply `paper_triangles_LOS.bin` and `paper_triangles_NLOS.bin`. The binary stream contains consecutive little-endian float32 `x,y,z` vertex triples, three vertices per triangle, grouped by building in JSON order.
- `LOS_paper_predictions.csv` and `NLOS_paper_predictions.csv` include `ProposedModel_dB`, `DirectBlocked` and baseline predictions. The NLOS runner also records the selected branch and breakpoint coordinates. A link without a usable NLOS corner can return a missing prediction.

## Scope

The archive covers the proposed model's LOS and NLOS path-loss implementation. The synthetic outputs exercise the model with openly shareable inputs. In a local regression check with identical inputs, the exported kernels reproduced the frozen source snapshot's proposed-model outputs exactly at 77 LOS and 106 NLOS receiver positions. The tested batch inputs and entry point did not reproduce the archived Figure 6 red curves. With receiver-index pairing, the RMSE between those curves and the batch output was 7.55 dB for LOS and 30.67 dB for NLOS. The archive therefore supports testing the implementation on other scenes. Exact reproduction of Figure 6 still requires identifying the original inputs and execution workflow. Field measurements, original maps, manuscript files, Sionna RT outputs and Doppler and angular-spread analysis are outside this archive.
