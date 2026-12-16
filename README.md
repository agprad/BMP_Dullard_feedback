# Drosophila BMP patterning

MATLAB simulations of the Umulis et al. (2006) model.

Open the repository root in MATLAB and run `setup_bmp` once per session.
It adds the model folders to the MATLAB path.

| Stage | Code and inputs | Where to start |
| --- | --- | --- |
| [1 · Umulis 2006](01_umulis2006/) | Main paper reconstruction, supplementary models, and MatCont data | `reproduce_umulis2006` |

## 1. Reproduce the main computational panels

```matlab
setup_bmp
results = reproduce_umulis2006();
sensitivity = reproduce_umulis2006_sensitivity();
diagnostics = validate_umulis2006();
```

The first call creates `output/umulis2006/results.mat` for the other two.
This reconstruction uses half-domain step sources and uniform Tolloid.
See the [reproduction notes](01_umulis2006/reproduction_notes.md) for the
figure coverage, assumptions, and differences from the published curves.

For the later case-by-case simulations, edit `modelCase` in
[`script_run_BMP_distributions.m`](01_umulis2006/script_run_BMP_distributions.m)
and run the script. Cases 1–4 cover receptor binding, receptor degradation,
feedback with decay, and feedback with endocytosis. Case 5 adds a delay.
Run `script_run_Figure14` separately for the mixtures of Cases 3 and 4.

The distribution script defaults to Case 4 with step sources. It uses
nominal boundaries at 50 and 150 µm from
the ventral midline and dorsal Tolloid, so its results can differ from the
standalone reconstruction above. A positive delay in Case 5 always uses
steps. Zero delay delegates to Case 4.

Figures 2c and 15 use [the saved equilibrium branch](01_umulis2006/matcont/case4_equilibrium.mat).
It contains `x`, `P0`, and `ActiveParams` from the MatCont 7.6 Case 4
continuation `Case4_eqm/EP_EP(1).mat`. Plotting requires no MatCont
installation. The Case 3 and 4 system definitions are in the same folder.

## MatCont 7.6

The [MatCont toolbox](MatCont7p6/) is included with its
[GPL v3 license](MatCont7p6/LICENSE) and [citation instructions](MatCont7p6/README.md).
To use the continuation GUI, open `MatCont7p6` in MATLAB and run `matcont`.
The toolbox includes the Windows 64-bit MEX files and their C sources.
Other platforms may require a configured MEX compiler. `setup_bmp` leaves
MatCont off the path because the BMP plots use a saved numerical branch.

## Local files

The repository includes the model inputs needed by these examples.
Generated results, saved figures, reference PDFs, scratch work, MatCont GUI
sessions, and MATLAB autosaves are excluded by [`.gitignore`](.gitignore).
