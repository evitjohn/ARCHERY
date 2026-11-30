# ARCHERY

**A**ggregating **R**epeated **C**ancer **H**eterogeneity via **E**volutionary
**R**econstruction anal**Y**sis

An R package for inferring the order in which genomic events are acquired
during tumour evolution, and for finding evolutionary trajectories that repeat
across patients in a cohort.

## What it does

Multi-region tumour sequencing gives a clone tree per patient, which fixes the
order of some pairs of events and leaves many others unresolved. ARCHERY pools
those partial orders across a cohort in two stages:

1. **Population-level ordering.** A Plackett–Luce model on partial rankings
   estimates a single backbone ordering over the cohort's event alphabet, and
   tests whether more than one ordering population is supported.

2. **Repeated trajectories.** Per-patient candidate trees are generated and
   scored with REVOLVER-style transfer learning, using the Stage 1 ordering to
   resolve ties that the trees alone cannot, then clustered to find
   trajectories shared between patients.

The event alphabet combines SNVs, indels and copy-number events, so a
trajectory can mix a driver mutation with an arm-level loss.

## Status

**Under active development.** The package is pre-release and the interface will
change. Method validation, benchmarking and applied analyses live on other
branches and are not yet public.

Published results and a stable release will be announced here.

## Licence

MIT. See `LICENSE`.

## Contact

Evit John — `erjohn@mdanderson.org`
