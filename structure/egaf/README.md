# EGAF → TALYS converter, format version 1

Source: https://github.com/AaronMHurst/python_egaf (original EGAF JSON files in `pyEGAF/EGAF_JSON`). The upstream README documents 245 target isotopes, 12,564 levels, 8,172 primary and 29,605 secondary transitions. This program converts the source without modifying the TALYS level database or automatically evaluating its measurements. It is a proposed input format for a future `egafread.f90` and hybrid HF cascade implementation, not a format supported by existing TALYS executables.

## Run

Python 3.9+ and Git; no third-party packages. On macOS, with TALYS in `~/talys`:

```sh
python3 convert_egaf.py --repo ~/python_egaf --output ~/talys/structure/egaf
```

A missing `--repo` path is cloned from the source repository. An existing clone is used as-is (no automatic pull or checkout). To use a pinned revision on the first clone, add `--ref COMMIT_OR_TAG`. To use a directory containing only JSON files, specify it with `--repo` and use `--no-clone`. Running again overwrites generated files atomically, but does not delete obsolete files. Check the manifest for failures or stale files. A clean output directory is recommended for release builds. `--strict` returns a nonzero exit status if any nuclide has REVIEW status; structural conversion failures or stale files always return nonzero.

```sh
python3 -m unittest -v test_convert_egaf.py
```

## Output

One file per **target** isotope, e.g. `Cl035.egaf` for Cl-35(n,g)Cl-36. `index.csv` provides nuclide-by-nuclide summaries; `diagnostics.csv` lists warnings and review flags; `manifest.json` identifies the git revision (where available), input hashes via index.csv, totals, failures and the exact generated file list. Do not distribute or automatically use stale files. Retain the upstream attribution and check applicable upstream data/software terms before redistribution.

## ASCII format

Whitespace-delimited list-directed Fortran records, with comment lines beginning `#`. A reader can skip all comments and read sequentially. All energies in MeV, cross sections in mb, half-lives in seconds, yields in photons per capture, spins in units of hbar. Missing nonnegative numeric values and unknown integer indices/flags are `-1`, unknown parity is `0`, unknown text is `-`, missing signed mixing ratio is `-999`. Text tokens use percent encoding for punctuation or whitespace that would interfere with Fortran reads. The EGAF indices are preserved; they are not TALYS level indices. The capture-state flag identifies levels owning primary transitions, not a universal bound level. No assumption is made that every level has a primary transition or every capture has a measured primary.

After comments:

1. `Z A Zres Ares status Nlevel Ngamma Nprimary Nsecondary` (9 integers). `status=0` REVIEW, `1` CANDIDATE. Neither status is a final evaluation; never automatically use a REVIEW nuclide. A candidate still requires physics validation.
2. `E_thermal Sn_AME dSn_AME Sn_EGAF dSn_EGAF xs_cap dxs_cap M dM` (9 reals). `M` is source isotopic correction; the line yields have **already** been corrected for isotopic abundance. Do not multiply by M again.
3. For each of Nlevel levels: `index capture E dE lifetime_flag half_life dhalf_life Nspin` (2 integers, 2 reals, integer, 2 reals, integer). `lifetime_flag` is the upstream `levelIsIsomer` flag; it is NOT a TALYS metastable designation (even ground states and femtosecond lifetimes can be flagged). Read Nspin following records: `J parity Jtent Ptent Jlimit spin_limits` (real, 4 integers, text). Ambiguous spin assignments are kept individually.
4. For each of Ngamma lines: `id primary candidate i j Ei Ej Eg dEg xs dxs Y dY alpha dalpha mult Mtent Massumed mix dmix Nint` (5 integers, 10 reals, text, 2 integers, 2 reals, integer). `primary=1` primary, `0` secondary, `-1` unknown. `candidate=0` means do not automatically adopt this line; `1` means preliminary QC passed. `i,j` are EGAF initial/final indices. `Eg` is the measured photon energy, not an excitation-energy difference. `xs,dxs` are isotopic production cross sections. `Y,dY` are the original JSON yields and uncertainties. `alpha,dalpha` are total conversion coefficient and uncertainty; upstream zeros are treated as unknown, since the current release uses zero placeholders. Positive supplied values are retained. The multipolarity and mixing information are retained without assigning absent values. Read Nint following records: `xs_elem dxs_elem xs_iso dxs_iso Y dY` (6 reals). These preserve all source intensity records. When Nint is exactly 1, the main gamma record duplicates its isotopic quantities for convenient reading; **do not sum them twice**. When Nint is not 1, the main gamma yield and cross sections are missing, and the nuclide is marked REVIEW.

## Validation and adoption policy

Checks include identity, units, source counts, level indices and placement, repeated transitions, consistency of isotopic correction and yield normalization, missing intensities, individual photon yield, primary yield sum and total observed photon energy. By default an excess above 2% in the individual yield, primary yield sum or energy budget marks a nuclide REVIEW; smaller excesses are warnings. This is a screening threshold, not a physical allowance. The HF calculation must enforce physical probability sums and handle uncertainties. A deficit is expected for incomplete schemes and does not imply a source error. Missing or unknown conversion coefficients prevent inference of total transition probabilities without extra nuclear-structure data. Correlations in the common normalization are not supplied by this converter.

Observed upstream examples: H-1 primary yield 1.000115; H-2 primary yield 8700; Zr-96 primary yield ~3.586 and one secondary yield ~36.64. These are preserved, not repaired. Some isotopes have only secondary data. Source yield inconsistencies may reflect measurement or elemental/isotopic normalization issues and require evaluation against the original ENSDF records. No clipping, renormalization, synthetic levels, or inferred unmeasured lines are introduced.

For HF use, map the EGAF level energies and compatible J/parities to the TALYS bound levels, and treat capture-state entries separately. Use the evaluated capture cross section times a validated yield to obtain gamma production cross sections. To constrain primary transition probabilities use conversion-corrected yields with the appropriate population/spin treatment, not raw photon yields indiscriminately. Retain non-adopted lines for comparison; line placement is required for HF constraints but not necessarily for an observed photon energy spectrum.

Test status: Python syntax and five regression tests on compact fixtures following actual upstream H-1/H-2 values and schema. Full repository conversion is not tested here because the runtime cannot access GitHub directly; actual source examples and file listing were inspected separately. The converter does not change TALYS source or implement the Fortran reader.
