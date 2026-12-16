# Drosophila BMP patterning

MATLAB simulations of the Umulis et al. (2006) model, a Dullard extension,
and measured Dpp and Sog production profiles.

Open the repository root in MATLAB and run `setup_bmp` once per session.
It adds the model folders to the MATLAB path. The Dullard parameter screen
uses `lhsdesign` from the Statistics and Machine Learning Toolbox.

| Stage | Code and inputs | Where to start |
| --- | --- | --- |
| [1 · Umulis 2006](01_umulis2006/) | Main paper reconstruction, supplementary models, and MatCont data | `reproduce_umulis2006` |
| [2 · Dullard](02_dullard/) | Case 6, parameter sampling, experimental pMad targets, and screen plots | `screen_dullard_drosophila` |
| [3 · Measured profiles](03_measured_profiles/) | Dpp and Sog inputs and the source functions shared by Cases 4 and 6 | `measured_dpp_sog_profiles(55)` |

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

The distribution script defaults to **Case 4 with measured profiles**.
Set `parameters.useMeasuredProfiles = false` in the script for the earlier
step sources. This version uses nominal boundaries at 50 and 150 µm from
the ventral midline and dorsal Tolloid, so its results can differ from the
standalone reconstruction above. A positive delay in Case 5 always uses
steps. Zero delay delegates to Case 4.

Figures 2c and 15 use [the saved equilibrium branch](01_umulis2006/matcont/case4_equilibrium.mat).
It contains `x`, `P0`, and `ActiveParams` from the MatCont 7.6 Case 4
continuation `Case4_eqm/EP_EP(1).mat`. Plotting requires no MatCont
installation. The Case 3 and 4 system definitions are in the same folder.

## 2. Screen the Dullard extension

Choose Case 6 in the distribution script for a single random parameter set.
For a small screen using step sources, run the following from the root.

```matlab
setup_bmp
steps = screen_dullard_drosophila(NumSamples=10, Seed=1, UseMeasuredProfiles=false);
```

Each screen compares the Case 4 reference and Dullard predictions against
the WT, homozygous `sog` mutant, and heterozygous `sog` mutant pMad data
in [02_dullard/data](02_dullard/data/). Use `DataDirectory` to supply a
different folder with the same filenames. Checkpoints go to
`output/dullard_screen/` by default. Load the `results` variable and call
`plot_dullard_screen(results)` or `plot_interrupted_dullard_screen(results)`.

## 3. Use measured Dpp and Sog profiles

```matlab
setup_bmp
profiles = measured_dpp_sog_profiles(55);
measured = screen_dullard_drosophila(NumSamples=10, Seed=1, UseMeasuredProfiles=true);
```

Using the same sample count and seed keeps the parameter draws identical
across the two screens. Measured profiles are the default for the screen.
The loader reads `s` and `t` from `dppavg.mat` and `sogprofile_wt.mat`
in [03_measured_profiles/data](03_measured_profiles/data/), normalizes
each signal by its peak, and interpolates it to cell centers from ventral
to dorsal midline. Dpp scales BMP secretion and Sog scales Sog secretion.
Tsg, Tolloid, and Dullard retain their step distributions.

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
