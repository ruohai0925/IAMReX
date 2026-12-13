# RKPM Flow Past Cylinder / Ellipsoid Tutorial

This tutorial shows how to generate RKPM weight mapping files (`rkpm_mappings.id` and `rkpm_mappings.lag`) from a Lagrangian marker point cloud (`.txt`) and run IAMReX with `particle_inputs.RKPM = 1`.

## Files in This Directory

- `GNUmakefile`: Builds the 3D parallel particle IAMReX executable (`PARTICLE_PARALLEL = TRUE`).
- `inputs.3d.flow_past_ellipsoid`: Example AMReX inputs file with RKPM enabled (`particle_inputs.RKPM = 1`).
- `test_cylinder_centers.txt`: Pre-generated body-frame Lagrangian marker coordinates for a cylinder (`# X Y Z` followed by `N` coordinate rows).
- `gen_mappings.sh`: Helper script that invokes `../../Tools/RKPM_weight/main.py` to generate `rkpm_mappings.id` and `rkpm_mappings.lag` in this directory. This could be used for spheres and ellipsoids.

## Prerequisites

Install the Python dependencies for the RKPM weight tools:

```bash
python3 -m pip install -r ../../Tools/RKPM_weight/requirements.txt
```

`numpy` is required for mapping generation (`main.py`), `scipy` is additionally
required for ellipsoid marker generation (`generate_ellipsoid_points.py`), and
`matplotlib` is needed for plotting or visualization.

## Step 1: Prepare the Lagrangian Marker Point Cloud (`.txt`)

You can either use the bundled cylinder point cloud (`test_cylinder_centers.txt`)
directly, or generate a new ellipsoid point cloud with
`../../Tools/RKPM_weight/generate_ellipsoid_points.py`:

```bash
python3 ../../Tools/RKPM_weight/generate_ellipsoid_points.py \
    -n 2830 \
    --axes 0.0437 0.0655 0.0437 \
    --mirror-axis y \
    --output ellipsoid_points.txt
```

Notes:
- `--axes A B C` specifies the x, y, and z semi-axis lengths directly in the supplied order (not diameters).
- `--mirror-axis` is optional (requires an even `-n`) and enforces mirror symmetry across the chosen axis plane. For example, `--mirror-axis y` generates markers that are symmetric across x-z plane.
- The generated file is centered at `(0, 0, 0)` (body frame) in `# X Y Z` format, ready for `gen_mappings.sh`.
- When running an ellipsoid case in IAMReX, match `particle_inputs.geometry_type = 2` and `particle_inputs.radius`, `radius2`, `radius3` in the inputs file to those body-frame semi-axes.

## Step 2: Generate `rkpm_mappings.id` and `rkpm_mappings.lag`

Use `./gen_mappings.sh` to convert a `.txt` point cloud into `rkpm_mappings.id`
and `rkpm_mappings.lag` in this directory.

Using the bundled cylinder point cloud:

```bash
./gen_mappings.sh
```

Using a generated ellipsoid point cloud (pass `--axes` matching the ellipsoid
semi-axes so marker surface area is computed accurately):

```bash
./gen_mappings.sh ellipsoid_points.txt --axes 0.0437 0.0655 0.0437
```

Rotating the geometry around the z-axis in the x-y plane (no modification to
the inputs file is required):

```bash
./gen_mappings.sh test_cylinder_centers.txt --angle -45
```

To specify a custom Python interpreter or AMReX inputs file:

```bash
PYTHON=/path/to/python3 INPUTS=inputs.3d.flow_past_ellipsoid ./gen_mappings.sh ellipsoid_points.txt --axes 0.0437 0.0655 0.0437
```

Under the hood, `gen_mappings.sh` runs:

```bash
python3 ../../Tools/RKPM_weight/main.py \
    --solver rkpm \
    --transport file \
    --inputs inputs.3d.flow_past_ellipsoid \
    --geometry <GEOMETRY_TXT> \
    --body-frame \
    --output-prefix rkpm_mappings \
    [extra options...]
```

Key options for `main.py`:
- `--inputs`: AMReX inputs file supplying the grid (`prob_lo`, `prob_hi`, `amr.n_cell`, `amr.max_level`) and `particle_inputs.{x,y,z}`.
- `--geometry`: Three-column (`X Y Z`) Lagrangian marker `.txt` file.
- `--body-frame` / `--world-frame`: Coordinate frame of `--geometry`. Use `--body-frame` for coordinates centered at the origin so they are translated to `particle_inputs.{x,y,z}`; pass `--world-frame` if coordinates are already in the AMReX domain.
- `--axes A B C`: Explicit semi-axes of the marker surface in grid length units (recommended for ellipsoids, especially when tilted). If omitted, semi-axes are estimated from half the input point-cloud span before rotation.
- `--angle`: Rotation angle around the z-axis in degrees.
- `--output-prefix`: Prefix for the generated `.id` and `.lag` files (`rkpm_mappings` produces `rkpm_mappings.id` and `rkpm_mappings.lag`).

For additional options (configuration files via `--config`, ML weights, and MPMD
mode), see `../../Tools/RKPM_weight/README.md`.
