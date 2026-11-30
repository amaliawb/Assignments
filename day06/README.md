# Day 06: fixing a bug found in peer review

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
