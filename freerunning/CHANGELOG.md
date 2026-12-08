# Changelog

The versions of the free-running sequence generator (`generator/generate.py --version`). A change that alters the sequence for the same
command, library and seed is stated here.

## 1.0.0

- First version in use (Luciano, 2026-12-08).
- The default hard fraction is that of the ATLAS Phase-II pile-up, 0.410 / (209.590 + 0.410) = 0.195 %, from the weights of its two
  minimum-bias samples in `Campaigns/PhaseII.py` of the open Athena code (release 25.0, campaign of mu = 200), so that the sequences
  compare with it (#3). Up to 0.5.0 it was the fraction of the marking of the library, 0.347 % in `run4_2026-12-06`, which
  `--hard-fraction` still takes. `parameters_json` records `hard_fraction_source`.
- **The sequences change**: with the same command and seed, the bunch crossings and the number of interactions in each are the same;
  which interactions are hard, and so the events, change.

## 0.5.0

- LAr noise from the published measurements of the Phase-II front end instead of the CREST tag `LARElecCalibMCNoise-R4-00`, which is
  about six times lower (#1). Two independent parts: the analogue one, the input noise of ALFE2 (48 nA at 50 ohm, 153 nA at 25 ohm) over
  the current per count of the cell, with the correlation of the ring as before; and the white noise of the COLUTA ADC, 1.22 counts. The
  HEC and the FCal take the noise of the present electronics in energy. The low gain takes the analogue noise of the high gain, a lower bound.
  `lar_run4_constants_by_ring.csv` gains the columns of this noise; sources and limits in the `NOTICE.md` of the tables.
- **The LAr sequences change**: only the noise samples; the deposits, the pile-up and the truth are the same for the same command and
  seed. The Tile sequences are unchanged. The output format is unchanged; `sigma_hg` and `sigma_lg` of the `channels` tree are the two
  parts in quadrature.

## 0.4.0

- More than 128 passes over a sample, the copies repeating.

## 0.3.0

- The CR-RC^n family of the Tile pulse (`--crrc-n`, `--crrc-tau`), with one orbit of warm-up and one after for Tile channels, so that a
  family shares its deposits.
