# ATLAS Run 4 conditions used by Lorenzetti

The files in this folder are derived from **data of the ATLAS Collaboration**, so that Lorenzetti can use them without access to any ATLAS
service. They are **not covered by the GPL license of Lorenzetti**. Copyright CERN for the benefit of the ATLAS Collaboration. The sources
are reachable on the internet **without any account** and do not state a license; if you redistribute these files, keep this notice and cite
the sources. They describe the **ATLAS simulation and calibration**, not the detector as built for Run 4.

**Every number can be rebuilt from public sources** with the scripts of `geometry/scripts/atlas_conditions_run4/` (see its `README.md`):
the ATLAS COOL conditions database through the public Frontier server, the CernVM-FS repository `atlas-condb.cern.ch` (free client, no
account), the CREST service and the open Athena code (gitlab.cern.ch/atlas/athena, branch `release/25.0.21`, readable without login).

**One value per layer and |eta|**, the same on both sides: Lorenzetti uses no per-channel constants. EMB, EMEC and HEC: one ring per
(wheel, sampling, region, eta index) of the ATLAS cell identifier, at the nominal |eta| of the Lorenzetti cell (`abs_eta_min` =
`abs_eta_max`); FCal: bands of |eta| 0.1 wide per module (`ring` = 1000 + floor(|eta| / 0.1)). A cell takes the row of its layer and |eta|.
Constants: median over the cells of the ring, with the number of cells more than 5% away from it in `<quantity>_n_off5pct`.

## `lar_run4_constants_by_ring.csv` (1003 rings)

| Column | Meaning | Source |
|---|---|---|
| `fsampl_mc` | sampling fraction of the simulation | COOL `/LAR/ElecCalibMC/fSampl`, global tag `OFLCOND-MC21-SDR-RUN4-02`, run 350000 |
| `adc2mev_hg_mc` | MeV per ADC count, high gain, of the official Run 4 simulation with the COOL global tag (the Run 3 electronics): ramp × DAC2uA × uA2MeV / Mphys/Mcal × HVScaleCorr, as Athena 25.0.21 combines them for simulation (`LArRecUtils/python/LArADC2MeVCondAlgConfig.py`) | COOL `/LAR/ElecCalibMC/{Ramp, DAC2uA, uA2MeV, MphysOverMcal, HVScaleCorr}`, same global tag and run |
| `ramp_hg_mc` | ramp (c1) of the high gain of that simulation | COOL `/LAR/ElecCalibMC/Ramp` |
| `ramp_r4_hg`, `ramp_r4_lg` | ramp (c1; c0 is zero) of the Phase-II front-end board (FEB 2), high and low gain | CREST, global tag `COND-MC21-SDR-RUN4-06`, tag `LARElecCalibMCRamp-R4-00` |
| `noise_adc_r4_hg`, `noise_adc_r4_lg` | noise of the FEB 2 in ADC counts as stored in CREST; not used for the noise since generator 0.5.0 (see below) | CREST, tag `LARElecCalibMCNoise-R4-00` |
| `ua_per_gev_mc` | current per deposited energy of the cell, µA per GeV (1000 / uA2MeV); agrees with Tables 3.2 and 3.3 of ATLAS-TDR-027 (p. 27) | COOL `/LAR/ElecCalibMC/uA2MeV` |
| `na_per_count_r4_hg` | nA per count of the FEB 2 high gain: `ramp_r4_hg` × DAC2uA | CREST ramp and COOL `/LAR/ElecCalibMC/DAC2uA` |
| `impedance_ohm` | input impedance of the Phase-II preamplifier, 50 or 25 Ω, from the full scale of the high gain (below) | derived |
| `eni_na_hg` | equivalent input noise (ENI) of the ALFE2 preamplifier and shaper, high gain, nA: 48 at 50 Ω, 153 at 25 Ω, with the ADC of the test board subtracted; `nan` in the HEC and FCal | JINST 19 (2024) C04019, arXiv:2402.08901, Table 1 |
| `noise_mev_hg_mc` | noise per sample of the simulation of the present electronics, high gain, MeV: noise in counts × `adc2mev_hg_mc` | COOL `/LAR/ElecCalibMC/Noise`, tag `LARElecCalibMCNoise-IOVDEP-00`, same global tag and run |
| `analogue_noise_counts_hg`, `analogue_noise_counts_lg` | analogue noise per sample in counts of the FEB 2, the one the generator uses (below) | derived |

The FEB 2 pedestal is one value for all channels: 8192 ADC counts in both gains (CREST tag `LARElecCalibMCPedestal-R4-00`). MeV per ADC count
of the FEB 2: `adc2mev_hg_mc * ramp_r4 / ramp_hg_mc`. CREST marks `COND-MC21-SDR-RUN4-06` as scenario "test" ("Migration global tag"):
these values may change. The CREST payloads are ordered by the LAr online hash; the link to the cells is the simulation cabling
`/LAR/Identifier/OnOffIdMap`, tag `LARIdentifierOnOffIdMap-012` (the tag Athena 25.0.21 sets for simulation,
`LArCabling/python/LArCablingConfig.py`).

**LAr noise (generator 0.5.0).** The CREST noise of the FEB 2 (1.4 counts, 9 MeV per sample in the middle layer of the EM barrel) is
about six times below the published measurements of the Phase-II front end, so the noise is built from those:

- analogue part, high gain: `eni_na_hg` / `na_per_count_r4_hg` counts. In the middle layer of the EM barrel this is about 54 MeV per
  sample; the Phase-II TDR asks for "the order of 50 MeV on a single sample" there (ATLAS-TDR-027, p. 30).
- impedance: `na_per_count_r4_hg` takes two values, which put the 24 575 counts above the pedestal at 0.087 and 0.435 mA, the 0.08 mA
  (50 Ω) and 0.45 mA (25 Ω) of the high gain of ALFE2 (same Table 1). 50 Ω: presampler and front layer; 25 Ω: middle and back layers,
  EMEC inner wheel and FCal, as in the article (section 2) and in the TDR (pp. 26-27).
- HEC: its preamplifiers are in the cryostat and are not replaced (ATLAS-TDR-027, pp. 75 and 173), and no noise of its Phase-II chain is
  published; it takes `noise_mev_hg_mc`, the noise of the present electronics, in energy.
- FCal: also `noise_mev_hg_mc`. The ENI depends on the capacitance of the cell and was measured with the 1.5 nF of the EM layers. In
  current (noise in MeV times `ua_per_gev_mc`), the present noise is 43 nA in the EM barrel front and 128 nA in its middle layer, within
  10-20% of the ENI of ALFE2 at the same impedance, but 380 nA in the first FCal module: the FCal cells are not those of the measurement.
  Taking the present noise assumes that the new preamplifier behaves as the present one on the same cell, which is what the EM layers
  show. The official Run 4 simulation with the COOL global tag also uses the present FCal noise.
- low gain: the analogue noise of the high gain, in current (in energy in the HEC and FCal), so `analogue_noise_counts_lg` =
  `analogue_noise_counts_hg` × `ramp_r4_hg` / `ramp_r4_lg`. No low-gain ENI is published: this is a lower bound.
- ADC part: white, 1.22 counts RMS in both gains, the COLUTA ADC with its inputs shorted (IEEE Open J. Solid-State Circuits Soc. 5 (2025),
  doi:10.1109/OJSSCS.2025.3573904, p. 13). It is a constant of the generator, not a column.

Limits: the ENI was measured with the nominal detector capacitance (330 pF at 50 Ω, 1.5 nF at 25 Ω) and one peaking time (38 and 46 ns),
and is used for every cell of that impedance; the correlation between samples of the analogue part is that of the present electronics.

## `lar_run4_noise_autocorr_by_ring.csv`

The correlation of the LAr noise between samples 1 to 4 apart, per ring, for the high and the medium gain (the medium one is the one to use
for the Run 4 low gain): COOL `/LAR/ElecCalibMC/AutoCorr`, same global tag and run. The simulation stores one vector per ring; in the FCal
bands, the mean of the vectors of the band. Beyond 4 samples the correlation is not measured.

## `lar_run4_pulses_by_ring.csv`

The LAr pulse per ring and gain (high and medium), 0.5 ns apart, peak 1 at t = 0, total area zero. Source: the physics waves of the Response
Transformation Method, one per channel, COOL `/LAR/ElecCalibOfl/PhysWaves/RTM`, tag `LARElecCalibOflPhysWavesRTM-RUN2-UPD3-00`, run 520451
(data global tag `CONDBR2-BLKPA-2026-01`, cabling tag `LARIdentifierOnOffIdMap-RUN2-001`). These are the pulses of the **present** LAr
electronics: no per-channel pulse of the Phase-II electronics is public. The FCal waves in that folder are 156 ns long; after them the pulse
continues with straight lines through the 32 samples at 25 ns of the `LArPileupShape` of the channel (COOL
`/LAR/ElecCalibOfl/LArPileupShape`, tag `LARElecCalibOflLArPileupShape-RUN2-2018`), placed and scaled by least squares on the measured wave.
How the pulse of a ring is made: each wave normalised to its peak with the peak at t = 0, resampled to 0.5 ns, the mean over the cells, a
constant subtracted so that the area is zero, and the peak brought back to 1; left out are waves still above 5% of their peak at their last
point and cells whose peak time is more than 10 ns from the median of the ring.

## `tile_run4_sampling_fraction_by_ring.csv` (41 rings)

Section, sampling and tower (both sides and both PMTs together): the median over the PMTs of the sampling fraction of the ATLAS simulation
of Run 4, COOL `/TILE/OFL02/CALIB/SFR`, tag `TileOfl02CalibSfr-SIM-07` (the tag Athena 25.0.21 forces for the Run 4 geometry), run 350000,
with the drawer defaults and the channel to cell map of the open Athena code (`TileCalibUtils.cxx`, `TileCablingService.cxx`). The source keeps
the Run 1 arrangement in 32 drawers; a few PMTs have values that come from that arrangement, and the median of a ring is not affected by them.

## `tile_run4_scale_by_ring.csv` (41 rings)

The energy scale and the photoelectron yield of the Tile simulation of Run 4, median per ring (section, sampling, tower). Athena 25.0.21
turns the visible energy of a hit into counts as counts = energy x sampling fraction / (MeV per count) (`TileDigitsMaker.cxx`), the MeV
per count being the chain of `TileEMScale::calibrateChannel` (`TileEMScale.cxx`): four slopes of the channel that divide the amplitude
(`TileCalibDrawerFlt::getCalib`, version 1), from the simulation COOL folders `/TILE/OFL02/CALIB/CIS/FIT/LIN`, `/LAS/LIN`, `/CES` and
`/EMS` (tags of `OFLCOND-MC21-SDR-RUN4-02`: `TileOfl02CalibCisFitLin-COM-00`, `TileOfl02CalibLasLin-COM-00`, `TileOfl02CalibCes-SIM-12`,
`TileOfl02CalibEms-COM-00`; run 350000). The non-linear tables (`CIS/FIT/NLN`, `LAS/NLN`) have fewer than two points and are the identity.
Result: 11.637 MeV per count in the A and BC cells (81.84 counts per pC and 1.05 pC per GeV), 9.698 in the D cells (cesium slope 1.2),
others in the E cells; values of the present 10-bit electronics (`mev_per_count_legacy_*`). `photoelectrons_per_gev`: the second value of
`/TILE/OFL02/CALIB/SFR` (`TileOfl02CalibSfr-SIM-07`), used by `TileHitVecToCntTool.cxx` for the photoelectron statistics (70 in most
rings). Script: `geometry/scripts/atlas_conditions_run4/tile_scale.py`.

## `tile_run4_noise_by_ring.csv` (41 rings × 2 gains)

The Tile noise per sample, converted to the counts of the Phase-II front-end (FENICS), per ring (section, sampling, tower; both sides, every
phi, both PMTs) and gain. Source: the sample noise of the ATLAS Run 4 simulation, COOL `/TILE/OFL02/NOISE/SAMPLE`, tag
`TileOfl02NoiseSample-TwoGauss-24` (from the global tag `OFLCOND-MC21-SDR-RUN4-02`), run 350000. As in the ATLAS digitisation
(`TileSimAlgs/src/TileDigitsMaker.cxx`), the noise of a sample is a double Gaussian: `sigma1_counts` with probability `w_sigma1`,
`sigma2_counts` otherwise. The simulation values are those of the present electronics (10-bit ADC, high gain up to 12.5 pC, low gain up to
800 pC; ATLAS-TDR-028, pp. 95-96) and are kept in the `*_legacy_counts` columns. Conversion, keeping the charge: the quantisation of the
10-bit ADC (1/sqrt(12) count) is taken out of each sigma in quadrature, and the sigma is multiplied by the charge per count of the present
electronics over that of the FENICS (12-bit ADC, ATLAS-TDR-028, p. 96; gain ratio 40 and low gain up to 1050 pC, PoS(ICHEP2020)860, p. 4;
so the high gain goes up to 26.25 pC): × (12.5/1023)/(26.25/4095) = 1.905 in high gain, × (800/1023)/(1050/4095) = 3.050 in low gain.
Each parameter is the median over the PMTs of the ring, without the dead channels (`n_dead`).

## `hllhc_bunch_train_ip1.csv`

The bunch-crossing slots of one LHC orbit (3564) at the ATLAS interaction point, as runs of colliding (1) and empty (0) slots: 2748
colliding bunch crossings. This file is not ATLAS data: it is derived from the HL-LHC baseline 25 ns filling scheme of the standard
production mode, `25ns_2760b_2748_2492_2574_288bpi_13inj_800ns_bs200ns` (2760 bunches per beam, 2748 collisions in IP1 and IP5; HL-LHC
Technical Design Report, CERN-2020-010, Table A-3, p. 347), as published in the examples of the FillingPatterns package
(https://github.com/giadarol/FillingPatterns). That repository declares no license, so its file is not copied here; `bunch_train.py`
downloads it and checks that it gives this table.

## `lar_phase_by_ring.csv` (LAr rings) and `tile_phase_by_ring.csv` (41 rings)

The sampling phase per ring: the time, after the time of flight, at which the energy of hard events arrives in the cells of the ring, so
that the samples of the free-running sequence fall on the peak of the pulse. These two tables are not ATLAS data: they are measured on the
output of Lorenzetti itself, the free-running hits of 200 blocks of its hard minimum-bias production `a3_hard_v1` (10 000 events with a jet
or a photon of high transverse momentum, the selection of the ATLAS sample 800831), with the time convention of the ATLAS simulation
(`CaloHitMaker.cxx`). The blocks are listed in `geometry/scripts/atlas_conditions_run4/inputs/a3_hard_v1_phase_blocks.txt`; the recipe
`freerunning/production/` makes them again, and `phase_by_ring.py` gives these tables from them (method in its header). The LAr rings are
those of the LAr tables above.

## Numbers of the electronics and of the beam (no table)

| Quantity | Value | Source |
|---|---|---|
| Tile ADC | 12 bits, 40 MHz | ATLAS-TDR-028, p. 96 |
| Tile gains | ratio 40 (gains 0.4 and 16), low gain up to 1050 pC | PoS(ICHEP2020)860, p. 4 |
| Tile scale | MeV per count of the ATLAS Run 4 simulation × 0.525 = (26.25 pC / 12.5 pC) × (1023 / 4095) | present high gain up to 12.5 pC = 800 pC / 64 (ATLAS-TDR-028, pp. 95-96); FENICS high gain 1050 pC / 40 |
| Tile pedestal | 90 counts, both gains | twice the median pedestal of the simulation (45 counts at 10 bits, `pedestal_legacy_counts`) |
| Tile pulse | CR-RC⁴, h(t) = (t/nτ)ⁿ exp(n(1 − t/nτ)), n = 4, τ = 10 ns, peak 1 at t = nτ | the standard CR-RCⁿ shaper (e.g. Electronics 14 (2025) 493, doi:10.3390/electronics14030493); FWHM 47.2 ns, close to the 50 ns of the FENICS (PoS(ICHEP2024)885, p. 4) |
| Tile long tail (optional, off by default) | first-order AC coupling of the pulse, total area zero, τ = 50 µs by default | a choice of the model, not a measured value |
| LAr ADC | 15 bits: full scale 32767 counts, pedestal 8192 | Nuovo Cim. 48 C (2025) 122, p. 3; pedestal: CREST (above) |
| Pile-up | Poisson, mean 200 interactions per colliding bunch crossing | ATLAS-TDR-028, pp. 1 and 17 (instantaneous luminosity up to 7.5 × 10³⁴ cm⁻²s⁻¹) |
