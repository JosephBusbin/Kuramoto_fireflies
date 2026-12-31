# figures/

Final renders live here, under stable filenames. This directory is **tracked** by git, unlike
`media/`, which is Manim's scratch space and is ignored.

The reason for the split is that Manim stamps its own still-frame filenames with its version
number, e.g. `InfiniteKuramotoBifurcation_ManimCE_v0.22.1.png`. Linking to those from `README.md`
would break on the next Manim upgrade, so renders are copied here under fixed names instead.

## Populating it

Render the scenes, then copy them across:

```bash
# compute the cached PRC sweeps first (needed by scenes 5 and 6)
python kuramoto_led_firesync_bifur.py --compute

# videos
manim -qh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameter
manim -qh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameterIncoherence
manim -qh kuramoto_3d_sync.py Kuramoto3DSynchronization
manim -qh kuramoto_k_bifur_sim.py InfiniteKuramotoBifurcation
manim -qh kuramoto_led_firesync_bifur.py LedFiresyncBifurcation
manim -qh kuramoto_led_firesync_bifur.py PRCShapeComparison

# still frames (same list, -sqh instead of -qh)
manim -sqh kuramoto_ord_par_sim.py InfiniteKuramotoOrderParameter
# ... etc, see "Still frames" at the end of ../README.md

# then copy into this directory
python ../make_figures.py --check   # report what is missing or stale
python ../make_figures.py           # do the copy
```

`make_figures.py` deliberately refuses to copy a render older than the script that produced it.
That guard is not housekeeping here: the PRC scenes changed model *and* changed what the $K$ axis
means, so an older render carrying the same scene name is wrong rather than merely out of date.

## Expected contents

| file | scene |
|---|---|
| `01_order_parameter_sync.{mp4,png}` | $r(t)$ rising to the coherent state, $K = 4 > K_c$ |
| `02_order_parameter_decay.{mp4,png}` | $r(t)$ decaying from $r_0 = 0.95$, $K = 1.5 < K_c$ |
| `03_ensemble_3d.{mp4,png,gif}` | $N = 1000$ Gaussian ensemble, 35 tracked oscillators flashing; the gif is a small copy of the mp4 for the main README |
| `04_pitchfork_bifurcation.{mp4,png}` | $r_\infty$ vs. $K$ with $K_c = 2\gamma$ marked |
| `05_prc_bifurcation.{mp4,png}` | PRC sweep, mean over seeds with $\pm 1$ SD band |
| `06_prc_shape_comparison.{mp4,png}` | symmetric PRC vs. asymmetric PRC vs. sine |

One caveat on `03_ensemble_3d.png`. Manim's `-s` flag renders a scene's **final** frame, and
by then the ensemble is synchronized — so every sphere carries the *same* colour, and the
frame happens to fall between flashes, leaving them all blue. That is the synchronized state,
not an empty one: phase is encoded in colour, so coherence means uniformity, and a single
frame cannot distinguish "all in step, between flashes" from "nothing happening". The
mid-run frames of the video, where the population is still incoherent, show the mixed
blue/yellow speckle. Watch the mp4 for this scene; the png is a thumbnail, not the result.

`03_ensemble_3d.gif` is made from the mp4 with ffmpeg, not by `make_figures.py`, so remake it
after a new render:

```bash
ffmpeg -y -i figures/03_ensemble_3d.mp4 -vf "fps=12,scale=480:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=64[p];[b][p]paletteuse=dither=bayer:bayer_scale=4" figures/03_ensemble_3d.gif
```

## The extension figures

Everything above concerns the six Manim renders. The extension's figures are **not** Manim
output and `make_figures.py` does not know about them: they are matplotlib, written straight
into this directory as `.pdf` for typesetting and `.png` for the markdown, and they
regenerate from a cached sweep without re-solving.

```bash
python ../plot_population.py         # 13, 14, 16 from data/population_model.npz
```

| file | content |
|---|---|
| `13_coherence_vs_light.{pdf,png}` | night-averaged and plateau coherence vs. $I$; and the $K-I$ collapse |
| `14_population_trajectories.{pdf,png}` | $N_n$ vs. year for a ladder of intensities |
| `16_persistence_window.{pdf,png}` | the $(I, r^\ast)$ plane — synchrony survives the light, the population does not |

**The numbering has gaps on purpose.** Figures 07, 09 and 11 belong to extension 1, the time
a population takes to synchronize, which lives on the `both-extensions` branch along with
&sect;7 of `RESULTS.md`. Figures 08, 10, 12 and 15 belong to the longer treatment on the
`extended` branch. `main` deliberately carries neither. Numbers were left in place rather
than closed up so that the three branches agree about what each figure is.

The script reads its cache and will tell you which `--compute` to run if it is missing.
The staleness guard described above does not apply to it; regenerating is cheap, so if in
doubt, re-run the command.

## Current status

Populated. Figures 01-06 were rendered against the code as it stands in this revision, with
`manim -qh` for the videos and `manim -sqh` for the stills, and copied across by
`make_figures.py` (which refuses any render older than its script, so the names cannot drift out
of sync with the model).

If rendering fails on your machine before it draws anything, read the activation warning in
[`../README.md`](../README.md) first — an unactivated conda environment kills the renderer in a
way that looks like a Manim bug and is not one.
