# quast_combine
Merge separate [QUAST](https://github.com/ablab/quast) runs into one report, as if run together. Python 3, no dependencies.

```
quast_combine.py [-o OUT] [-l LABELS] [-a] [-f] [--list] RUN[::SEL] ...
```

- `RUN`: `report.html`, or a QUAST output dir
- `::SEL`: keep only some assemblies of a run (`::1,3-4` or `::name`)
- `-o`: output dir (default `combined_quast_results`)
- `-l`: column labels, one per RUN, comma separated (default: run dir names)
- `-a`: keep all assemblies, don't ask
- `-f`: combine even if reference or `--min-contig` differ
- `--list`: list assemblies in each RUN, then exit

Writes `report.{html,tsv,txt}` and `transposed_report.{tsv,txt}`.

```
quast_combine.py -o both runA runB/report.html::2
```

Feature/operon plots and `--split-scaffolds` labels come from the first run only.

GPLv2, see `LICENSE`. The colour palette is from QUAST (GPLv2). Written with AI assistance (Claude).
