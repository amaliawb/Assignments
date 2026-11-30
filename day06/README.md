# Day 06: a bug fix from peer review and two new features

In day06 I fixed a bug that another student found in my app, and added two new features: a **one-page
summary** of every run, and **your own colors** for the populations in the plots.

This is my FACS vs scRNA-seq web app from [day04](../day04) (where I also added the day05 tests), copied
here for day06. The app compares urine cell populations measured with FACS (BD S8, gated in FlowJo) and
with 10x Flex single-cell RNA-seq: it puts the cells of both methods into the same populations, calculates
the proportion of each population per person, and compares the two methods, the patient groups and a
reference atlas.

The full explanations from the earlier days (how the app works, every page and option, the tests) are
in [old_readmes/](old_readmes):
- [old_readmes/README.md](old_readmes/README.md): the day04 README (what was built and how)
- [old_readmes/WHAT_THE_APP_DOES.md](old_readmes/WHAT_THE_APP_DOES.md): what the app does with your files, without code
- [old_readmes/HOW_THE_CODE_WORKS.md](old_readmes/HOW_THE_CODE_WORKS.md): the code, function by function
- [old_readmes/TESTS_README.md](old_readmes/TESTS_README.md): every business-logic test and why it is there

## How to run

```bash
cd day06
python -m pip install -r requirements.txt
python -m flask --app app run --port 5050
```
Then open http://localhost:5050. On Windows you can also just double-click `start_app.bat`.

The tests:
```bash
cd day06
python -m pytest
```

All third-party libraries are in `requirements.txt`: flask, pandas, numpy, scipy, matplotlib, openpyxl,
anndata, h5py, and pytest for the tests.

## The problem

Shiraz (ShirazNH) tried my app and opened [issue #1](https://github.com/amaliawb/Assignments/issues/1):

> One small thing I noticed is that if a rerun fails, the previous results are also deleted.

She was right. On the setup page you can change the settings and press "Run analysis" again. The code
first deleted the `results/` folder of that run and only then started the analysis. So if the new run
stopped with an error (for example, if every scRNA-seq label is set to "Other", there are no cells left
to compare), the error was shown but the old results were already gone, and the results page of that
run didn't work anymore.

## The fix

Now the new run is written into a separate folder, `results_new/`:
- if the run works, the old `results/` is deleted and `results_new/` takes its place;
- if the run fails, `results_new/` is deleted and the old `results/` (and `run.json`, which the results
  page reads) stay exactly as they were. The setup page shows the error, says *"The results of your
  previous run were kept."* and has a link back to them.

The change is in `analyse()` in `app.py`, plus a small link in `templates/setup.html`.

I added two tests to `test_app.py`:
- `test_failed_rerun_keeps_the_previous_results`: a run that works, then a rerun that fails. The old
  result files, `run.json` and the results page must be the same as before, and no `results_new/`
  folder may be left behind.
- `test_first_run_that_fails_offers_no_old_results`: if the very first run fails there is nothing to go
  back to, so the page must not offer a link to old results, and no folder is left behind.

## New feature 1: a one-page summary

Until now the results were a long page with six sections, or a zip with dozens of tables and plots. That
is a lot to send to someone who just wants to know what came out. Now every run also makes
`summary.html`: one page with the main results that opens in any browser, can be printed (or saved as
PDF from the browser), and can be emailed as a single file. It has:
- the date and the FACS panel that was used;
- how many FACS samples, scRNA-seq samples (and people) and cells went in, and how many scRNA-seq
  labels were moved to another population;
- which groups were compared, and which populations were left out because scRNA-seq has no cells in them;
- the "Read this first" warnings (e.g. when a comparison can never be significant);
- the composition plot of every group, plus a table with the mean percentage of each population;
- the scRNA-seq vs FACS comparison per population: medians, the test, p, q (FDR) and whether it is significant;
- the colors of the populations.

The plot is put *inside* the HTML file (as text, base64), so the page doesn't need any other file. On the
results page there is a new **One-page summary** button, and the file is also in the results zip. From the
terminal, the program prints where the summary was saved.

In the code: `summary_html(...)` in `facs_vs_scrnaseq.py` builds the page from the results of the run.
All text from the data (group names, labels, notes) is escaped, so a name like `<b>` can't break the page.

## New feature 2: your own colors for the populations

Every population had a fixed color from a list. Now you can choose them. Under **Colors of the populations
in the plots** on the setup page there is a color picker for each population of the chosen FACS panel
(switching the panel shows that panel's populations), and a **Default colors** button to go back. You can
use the same colors as in FlowJo or in your lab's figures, and every plot of the run and the summary use them.

- Only the colors you changed are saved (per panel, in the run's `run.json`), so the setup page shows them
  again next time.
- Each run writes `population_colors.csv` with the color of every population and whether it was your own
  (there is a button for it on the results page, and it is in the zip).
- The colors only apply to that run. Afterwards the program goes back to the colors in SETTINGS, so one
  run never changes the next.
- The percentages written inside the colored bars are now white on dark colors and dark on light colors,
  so they can still be read on, say, yellow.
- A wrong color (not `#rrggbb`) or a population that isn't in the panel gives a clear error instead of a
  broken plot.
- In SETTINGS there is a new `CUSTOM_COLORS = {}` for colors you always want. From the terminal you can
  pass `--colors my_colors.csv` (columns `population` and `color`; the `population_colors.csv` of an
  earlier run can be edited and used).

In the code: `population_color(pop)` now returns your color if there is one, else the default.
`run_analysis(..., colors=...)` checks the colors (`check_colors`), uses them for the run and puts the old
ones back at the end. `text_color_on(color)` chooses white or dark text by how light the color is.

## Tests for the new features

In `test_business_logic.py` (new section 7, 6 tests):
- `test_is_hex_color`: `#1f77b4` and `#FFEE00` are colors; `red`, `#fff`, `1f77b4`, an empty value are not.
- `test_check_colors_lower_case_and_clear_errors`: colors are stored in lower case; an unknown population
  or a wrong color stops with a clear message.
- `test_own_color_replaces_only_that_population`: your color changes one population, the others keep theirs.
- `test_text_on_a_light_color_is_dark_and_on_a_dark_color_white`: dark text on yellow and white, white
  text on the default blue and on black.
- `test_summary_has_the_numbers_of_the_run`: on a tiny hand-made result, the summary shows the date,
  panel, number of cells (12,345), the percentages, the p-value, the left-out population, the number of
  changed labels, the colors, and the plot inside the page.
- `test_summary_escapes_text_and_works_without_plot_or_notes`: text like `<can't>` is escaped; without a
  plot there is no image, and without notes it says "No warnings."

In `test_app.py` (3 tests):
- `test_run_analysis_uses_your_colors_only_for_that_run`: a run with one own color writes it to
  `population_colors.csv` and the summary, the colors are back to SETTINGS afterwards, and a wrong color stops the run.
- `test_website_colors_are_used_remembered_and_checked`: a color picked on the setup page is used, only
  the changed color is saved in `run.json`, the page shows it again, and `yellow` (not a color code) is refused.
- `test_results_page_links_to_the_one_page_summary`: the results page links to the summary, it opens,
  and it is in the zip.

All **139 tests pass** (103 in `test_business_logic.py`, 36 in `test_app.py`).

## How I worked with Claude Code

- First I asked Claude to go over the "Day05 by ..." issues of the course and tell me what I need to do
  for this assignment. Then I asked it to pick two students whose repositories didn't have 2 issues yet.
  It cloned their repositories, ran their tests and apps, and told me which problems came up. It also gave
  me step-by-step instructions to run the apps myself and see the errors, and then I wrote the issues.
- Then I asked it to copy my app into day06 and fix what the issue on my repository said. It copied the
  files without the old runs and cache folders. It noticed that the hidden `.gitignore` hadn't been copied,
  which would have let the patient data in `default_flex/` go to GitHub, so it copied that too. Then it
  changed `analyse()` so the run goes into a new folder first, and wrote the two tests. To make sure the
  tests really catch the bug, it also ran them against the old code, where both failed, and against the
  new code, where all 130 tests pass.
