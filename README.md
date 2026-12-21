# DATES

**D**iagrams of **A**nnotated **T**2T **E**ukaryotic **S**equences: publication
plots of annotated fungal genomes, made straight from the whole-genome GenBank
file of [FIGS](https://github.com/TerpmikaelAAU/FIGS), funannotate or funannotate2.

## Install and run

```bash
pip install git+https://github.com/TerpmikaelAAU/DATES.git
dates circos genome.gbk -o genome_circos.png --title "Genus species STRAIN" --min-length 100000
```

`dates circos --help` lists the options. From a clone: `uv run dates ...`, tests
with `uv run --extra test pytest`.

The circos rings, outside in: chromosomes with telomeres, CDS by strand,
tRNA/rRNA, antiSMASH BGCs, CAZymes, GC. Output format follows the `-o`
extension (PNG, SVG, PDF).

## Caveats

- BGCs and CAZymes are read from CDS notes in the form funannotate writes
  (`antiSMASH: cluster_12 [NRPS]`, `CAZy:GH18`). Files without them, e.g.
  straight from NCBI, get empty rings.
- Telomeres are found in the sequence (`TTAGGG` on either strand by default,
  `--telomere-repeat`) up to 20 kb in from each end (`--telomere-search`), not
  only at the very end. An assembly can carry sequence past a telomere, e.g. a
  hifiasm fold-back that appends an inverted copy of the subtelomere to a
  contig end. Such a telomere is still drawn at the chromosome end, so check
  the report, which gives the distance (`end (2.4 kb in)`). The extra sequence
  is worth trimming from the assembly, along with any genes annotated on it.
- The rDNA array (tandem ~10 kb 18S-5.8S-28S units) shows up as one solid
  block on the rRNA ring. That block is real, not an annotation error.
- Use `--min-length` or `--exclude` to leave out the mitochondrion.

## Data

This repository is public and must hold no genome data. The tests build a
made-up genome, and `.gitignore` keeps sequence, annotation and image files
out of commits. Keep plots of unpublished genomes outside the clone.

## License

[MIT](LICENSE)
