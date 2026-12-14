# Corrections

All corrections live in `eemkit.corrections`. Each is a separate function
that returns a new dataset, records its parameters in the history, and
refuses to run twice or in an order that would give a wrong result.
No correction has default scientific parameters that depend on the
instrument or the sample: path lengths, Raman settings and scatter widths are
always passed explicitly.

| order | function | what it does | reference |
|---|---|---|---|
| 1 | `apply_spectral_correction` | multiplies by excitation/emission correction factors read from files | instrument-specific |
| 2 | `subtract_absorbance_blank` | `absorbance - blank_absorbance` | |
| 2b | `match_absorbance_dilution` | diluted samples only: absorbance rescaled to the EEM's dilution | Beer–Lambert |
| 3 | `correct_inner_filter` | `F * 10**((A_ex + A_em) / 2)`, path lengths required | Kothawala et al. 2013; Lakowicz 2006 |
| 3* | `skip_inner_filter` | no absorbance spectra: nothing computed, the reason recorded ([below](#without-absorbance-spectra)) | |
| 4 | `subtract_blank` | `intensity - blank_intensity` | |
| 5 | `normalize_raman` | divides by the water Raman area of the blank, or of a water EEM or scan ([below](#samples-in-another-solvent)) | Lawaetz & Stedmon 2009 |
| 5* | `skip_raman` | no water measured, or front-face: nothing computed, the reason recorded ([below](#without-raman-units)) | |
| 5b | `correct_dilution` | diluted samples only: `intensity * dilution_factor` | staRdom `eem_dilution` |
| 5c | `zap` | regions listed by hand set to NaN | drEEM `zapnoise`; staRdom `eem_setNA` |
| 6 | `remove_scatter` | Rayleigh/Raman bands, 1st and 2nd order, to NaN; optional zeros below Rayleigh | Thygesen et al. 2004 (zeros) |
| 6b | `interpolate_missing` | linear fill of the removed bands along em, ex or both | |
| 7 | `crop` | restrict the ex/em window | |

Why this order:

* The inner-filter effect also attenuates the water Raman signal inside the
  sample, so it is corrected before the blank is subtracted.
* The Raman area is taken from the blank before scatter removal, which would
  delete the Raman band itself.

Samples lacking an input (blank, absorbance) make a correction fail unless
`missing="keep"` (leave them uncorrected, flagged in a coordinate) or
`missing="drop"` is passed.

### Excitation 350 nm not measured

When `raman.ex` and `raman.em_range` are left at their defaults (ex 350,
em 381–426 nm) and the EEMs do not include ex 350, eemkit uses the measured
excitation closest to it, within 20 nm, and moves the window so that it
covers the same Raman shifts (wavenumbers): for ex 340 the window is
369.2–411.3 nm. A warning gives the window used, and the history records it.
Values you set yourself are never changed: if your `raman.ex` was not
measured, the run stops with an error.

## Without absorbance spectra

A fluorometer used on its own (a Cary Eclipse without a UV-Vis
spectrophotometer, for example) gives no absorbance, so the inner filter
cannot be corrected. eemkit does not skip the step silently:
`skip_inner_filter(ds, reason=...)` takes its place in the order, changes
nothing and records the reason in the history (and so in
`processing_record.json` and the report); `ife_corrected` is False for every
sample. In a project file:

```toml
[inner_filter]
apply = false
skip_reason = "no absorbance measured; samples diluted to A254 < 0.05"
```

The fluorescence path length is then not needed; the absorbance one is
still needed if absorbance files are paired (for the CDOM metrics).
Uncorrected fluorescence is too low where the sample absorbs, and more so
for the most concentrated samples, which can distort PARAFAC scores and
components. The correction is commonly left out only for samples of low
absorbance or diluted to it (Kothawala et al. 2013); the reason should say
which. The pairing table still pairs each EEM with its water blank, needed
for the blank subtraction and the Raman units; the absorbance columns stay
empty.

## Samples in another solvent

Raman units are the area of the Raman peak of pure water, whatever the
sample is in. Usually the blank is Milli-Q water and serves for both: it is
subtracted from the sample and its Raman area is the unit. When the samples
are in another solvent (methanol or ethanol extracts, for example), the
blank is that solvent: it must still be subtracted, but its Raman band is
not water's (methanol's C-H band at about 2840 cm⁻¹ falls at 389 nm at
excitation 350 nm, inside the 381-426 nm window, and would give a wrong
unit).

Measure pure water in the same session, with the same settings, and put it
in one of two optional pairing-table columns:

* `eem_raman_file`: a whole water EEM, read with the EEM reader;
* `raman_scan_file`: a single emission scan of water at the Raman
  excitation (`raman.ex`, 350 nm by default), as two columns, wavelength
  (nm) and intensity. Titles, units and an instrument log before or after
  the numbers are skipped (a Cary Eclipse scan exported as CSV reads as
  it is). The scan must cover the integration window (`raman.em_range`).

| sample_id | eem_file | eem_blank_file | eem_raman_file | raman_scan_file |
|---|---|---|---|---|
| E1 | `fluo/E1.csv` | `fluo/blank_MeOH.csv` | `fluo/MilliQ.csv` | |
| E2 | `fluo/E2.csv` | `fluo/blank_MeOH.csv` | | `scans/water_350.csv` |

The water is read as `raman_intensity` (a scan fills only the row at the
Raman excitation), spectrally corrected with the sample and the blank, and
used only for the Raman area; the blank is only subtracted. A row can have
one water measurement, not both. Rows with both columns empty use the blank
as before, so aqueous and solvent samples can share one table. The
coordinate `raman_reference` (`water EEM`, `water scan` or `blank`) and the
history (`n_from_water_eem`, `n_from_water_scan`, `n_from_blank`) say which
was used; `eemkit check` reports the counts.

**A blank that is not water is reported.** Where the area comes from the
blank, eemkit finds the peak of the blank in the integration window and
converts it to a Raman shift. If it is more than 250 cm⁻¹ away from water's
3400 cm⁻¹ (methanol and ethanol are 470-560 cm⁻¹ away), a warning names the
samples and they are listed in the history (`blank_peak_not_water`), so a
solvent blank cannot give wrong Raman units unnoticed. Blanks without a
clear peak in the window are not judged.

**Scatter.** Set the Raman shift of the solvent
(`scatter.raman_shift_cm1`): about 3400 cm⁻¹ for water, 2930 for ethanol
and 2840 for methanol. Solvents with more than one Raman band (ethanol also
has its O-H band near 3300 cm⁻¹) and water-solvent mixtures can list
further shifts, whose first- and second-order bands are removed with the
same widths:

```toml
[scatter]
raman_shift_cm1 = 2930
extra_raman_shifts_cm1 = [3300]
```

The solvent also shifts fluorescence spectra, so indices such as FI, HIX
and BIX, defined for natural waters, should be compared with values from
water samples with care.

## Without Raman units

Without any water measurement (samples in another solvent and no water in
the session) or for front-face measurements, the EEMs cannot be put in
Raman units. As for the inner filter, the step is not left out silently:
`skip_raman(ds, reason=...)` takes its place, changes nothing, sets
`raman_normalized` to False and records the reason in the history, the
processing record and the report. In a project file:

```toml
[raman]
apply = false
skip_reason = "front-face measurement of solid samples"
```

In the application, untick `Normalise to Raman units` and say why. The
intensities stay in the instrument's units: comparable between samples
measured with the same instrument and settings, not with other studies.
PARAFAC works the same (with the default scaling of each sample).

## Spectral correction

`ds.attrs["spectral_correction"]` is `"none"` until
`apply_spectral_correction` is used. Without it, Raman-normalised intensities
are consistent within one instrument but not comparable with other studies;
reports should say so.

```python
ds = C.apply_spectral_correction(ds, ex_factors="ex_corr.csv", em_factors="em_corr.csv")
```

Factor files have two columns, wavelength (nm) and factor; header lines and
`,` `;` tab or space separators are accepted. They must cover the whole
excitation and emission range of the EEMs (no extrapolation) and be positive.
With `convention="multiply"` (default) the files hold correction factors;
with `convention="divide"` they hold an instrument response (e.g. a reference
spectrum) and the EEMs are divided by it. The multipliers actually applied are
stored as `spectral_correction_ex` and `spectral_correction_em`. Data recorded
with the Cary Eclipse's own "Corrected spectra" ON are refused, so a
correction is never applied twice. eemkit ships no factors: they belong to
one instrument and must be measured.

In `eemkit.pipeline` the `[spectral]` section (`ex_factors`, `em_factors`,
`convention`) switches the step on; paths are relative to the settings file.

## Diluted samples

Optically dense samples are diluted before measurement (Kothawala et al. 2013
recommend it above A254 = 1.5 in a 1 cm cuvette). Two optional columns of the
pairing table give the dilution of each sample:

| column | dilution of the solution measured in |
|---|---|
| `dilution_factor` | the fluorometer (EEM) |
| `abs_dilution_factor` | the spectrophotometer (absorbance) |

A factor is final volume / sample volume (1 = undiluted, 2 = one part sample
plus one part water); an empty cell means 1. Text that is not a number, or a
number below 1, stops the processing with the samples named.

When either column is present, the pipeline:

1. rescales each absorbance spectrum to the dilution of its EEM
   (`absorbance × abs_dilution_factor / dilution_factor`; absorbance is
   proportional to concentration), so the inner-filter correction uses the
   absorbance of the solution that was in the fluorescence cuvette;
2. after Raman units, multiplies each EEM by `dilution_factor`, so the EEMs,
   the peaks and the PARAFAC scores describe the undiluted sample (as
   staRdom's `eem_dilution`); the blank is not multiplied;
3. reports the CDOM metrics for the undiluted sample: a254, a350 and SUVA254
   are multiplied by the dilution; slopes, SR and E2:E3 do not change.

FI, HIX and BIX are ratios and do not change with dilution.

## Removing bad data by hand (zap)

A spike, a lamp flicker or a bad excitation scan can be removed from one
sample without discarding the whole sample. List the regions in the
`[zap]` section of the project file:

```toml
[zap]
regions = [
  {sample = "Merse_2024-07_S3_R3", ex = [240, 250], em = [330, 360], reason = "spike"},
  {sample = "Farma_2024-11_S1_R1", ex = [300, 300], reason = "bad scan"},  # whole scan
]
interpolate = false   # or "em", "ex", "both"
```

* Each region is a sample with an excitation and an emission range in nm,
  inclusive; leaving a range out takes the whole range.
* The values become missing (NaN) right after Raman units, so the indices and
  PARAFAC both use the cleaned data. The regions, with their reasons, are
  recorded in the processing history; the removed cells are kept as the
  variable `zapped`.
* An index that needs a removed value is left empty, never computed on
  filled data.
* `interpolate` fills the zapped cells for PARAFAC with the same linear
  interpolation as the scatter bands; it is off by default. With
  `scatter.interpolate` on and `zap.interpolate` off, the scatter bands are
  filled and the zapped cells stay missing.
* An unknown sample, a range with no measured wavelength or a range written
  high-to-low is an error, so a typo never passes silently.
* eemkit never decides what to remove: look at the data, for example at the
  residual EEMs of the [report](parafac.md#outlier-diagnostics), and list
  the regions yourself.
