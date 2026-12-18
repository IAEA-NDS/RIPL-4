# Changelog

## 1.0 (2026-12-18)

Researchers and AI agents can query the same local RIPL-3 and RIPL-4
files through Python, the command line and the Model Context Protocol
(MCP). Save the query manifest to repeat a selection and check both the
source and the returned values.

Upgrading from 0.6.6? Review **Results that change** before reusing saved
tables. The data readers and query interfaces are unchanged from 1.0rc2.

### Development milestones leading to 1.0

Three Git tags mark the development work between the 0.6.6 and 1.0
releases. None was published on PyPI.

- **0.7 (2026-12-08)** corrected mass excess lookups for evaluated and
  theoretical tables, kept D1M E1 and M1 photon strengths separate, and
  preserved nuclide identifiers in CSV and JSON exports.
- **0.8 (2026-12-11)** added automatic detection of the RIPL-3 file layout
  and an explicit `version="ripl3"` option. The resonance reader preserved
  repeated measurements, including both p-wave records for Ca-40.
- **0.9 (2026-12-11)** introduced `RiplLibrary` so Python users could query
  RIPL-3 and RIPL-4 side by side. The command line and four experimental
  AI tools exposed the same queries and source checksums. The tools were
  available through direct function calls and MCP.

### New since 0.6.6

- `RiplLibrary` queries a chosen installation without loading whole sections.
  Each result carries its units, citation and source-file checksum, and a manifest
  that can be replayed.
- RIPL-3 and RIPL-4 directories are both read. The release is detected, or chosen
  with `version=`.
- The `riplpy` command queries data sets, replays manifests and writes tables or
  JSON Lines.
- `compare_chain()` compares mass models along an isotope chain and writes a
  bundle that can be verified later (`riplpy[analysis]`).
- Function tools and an MCP server give AI agents the same queries
  (`riplpy[mcp]`).
- Nuclides can be given as `'68Ge'`, `'Ge-68'`, `32068`, `(32, 68)` or
  `{'sym': 'Ge', 'N': 36}`.
- `to_dataframe()`, `to_csv()`, `to_json()`, `to_list()`, `to_numpy()` and
  `to_records()` return every source fit of a nuclide, not only the first. The
  RIPL-4 table of SLO fits with uncertainties gives 478 rows instead of 163. Pass
  `all_fits=False` for one row per nuclide.
- The BSkG3 combinatorial level densities give the cranking moment of inertia
  `Icr` and the ground-state deformations `beta20`, `beta22`, `beta30` and
  `beta32` from their block titles, and a save writes them back. The deformations
  repeat those of the BSkG3 mass table, rounded to two decimals; `Icr` is given
  nowhere else in RIPL-4. The RIPL-4 readme states no unit for it.
- `riplpy.load()` takes about a second and 0.1 GB of memory instead of a minute and
  8 GB. The discrete levels and the spin-dependent level densities of an element
  are read when they are first used. Lookups, filters and exports are called as before.
  The `data` of these tables is a mapping that reads on demand, not a `dict`; use
  `dict(db.data)` where a `dict` is required.

### Corrections

- RIPLpy 0.6.6 and an early 1.0 build lost the minus sign on
  `beta4` in 3,119 Myers–Swiatecki shell-correction rows from the RIPL-4
  GitHub table. Reload the source data and regenerate affected exports with
  the corrected reader.
- Combinatorial `get_total_density()` now uses RHOOBS, the total level
  density for the selected parity or sum of parities. The raw RHOTOT column
  remains available as `rho_tot` and is identified as state density.
- An early 1.0 build rejected proton numbers above 118, which hid 1975
  rows of the FRDM2012, HFB-27 and WS4 mass tables and 516 nuclides of the GDR
  systematics. Every element in `riplpy.elements`, up to 140, is accepted again,
  with systematic names such as ununennium (`Uue`) for 119. Element 134 is now
  named untriquadium; it carried the name of 135.
- The EMPIRE reader now puts the pairing correction in `Deltaf` and
  preserves third-barrier heights in source files that provide them. Level
  schemes now preserve gamma counts, energy shifts, and band assignments
  when written to ASCII. `gamma.to_level_index` indexes the zero-based
  levels list, and `gamma.to_level_number` retains the RIPL number.
- Legacy Mengoni–Nakajima shell corrections are keyed by the correct
  nuclide. RIPLpy reads both observed ATOMKI radial table layouts and the
  Coulomb record in optical reference 5420 from the 2026 summary file.
- Pass `model=` or `wave=` when using a complete nuclide selector with
  the convenience getters. Ambiguous positional arguments and fractional
  proton or mass numbers raise an error. Reloading a partial installation
  no longer leaves tables from the previous installation accessible.

### Results that change

Regenerate exports that used any of these tables.

- **D1M strength functions.** In RIPLpy 0.6.6, `gamma.gsf.load_all()` (also run by
  `gamma.load(include_heavy=True)`) read the D1M E1 and M1 files into the same
  `fE1` field, and the file read last won. For Fe-56 the first value could be
  4.305e-13 MeV^-3 (M1) instead of 2.59e-12 MeV^-3 (E1). It now reads E1 only.
  `gamma.d1m.load_element(..., multipolarity='m1')` also returned M1 strength as
  `fE1`; the fields are now `fM1` and `fM1_T`.
- **Unreported values.** An early 1.0 build read dashes in the RIPL-3
  p-wave resonance table as 0.0. The spacings of Tc-99, Nd-146 and Nd-148 are now
  `None`. The RIPL-4 table of SLO fits with uncertainties prints one V-51
  uncertainty as `NaN`. It is now `None`, and queries and JSON Lines exports of
  that table no longer fail.
- **RIPL-3 strength functions.** `Str` is `None` for the 34 nuclides whose s-wave
  strength function is printed as 0.00, as it is for the same nuclides in RIPL-4.
- **Bk-243 fission path.** The BSkG3 file gives two paths for this nuclide. RIPLpy returns
  the one that agrees with the BSkG3 barrier table, not the other one as before.
- **Bk-282 level density.** The T-HFB file gives two tables for this nuclide, which differ
  above 17 MeV, and none for Bk-292. RIPLpy returns the first, not the second as before.
- **ATOMKI alpha potentials.** `ZP` is `None` for the 2404 files that do not give the charge
  of the projectile. It was 0.
- **Experimental photon strength.** `f` is read from the column labeled as strength.
  Two photonuclear files (He-4 and Se-78) gave the energy bin width instead.
  Six files give lower or upper limits and 30 give strengths in arbitrary units. These
  are now in `f_lower`, `f_upper` and `f_relative`, and `f` is `None`.
- **Home folder.** `~` is expanded in `RIPL_LOCATION` and in `~/.riplpyrc`.
- **Selectors.** NumPy integers work in every selector. `in_ripl()`, `in_sections()` and
  `in_dbs()` take names and pairs such as `'Pb-208'` and `(82, 208)`, which returned
  `False` before. So do `get()`, `set()`, `remove()`, `get_fits()` and `in` on a loaded
  table, where `get('Pb-208')` said that the nuclide was not in the database.
  `Element(Z=26.9)` and filters that can match nothing, such as
  `filter(Z='82')`, raise an error.
- **Optical references.** With the older optical files of RIPL-4, whose reference numbers
  lead to other papers, the pages of `RiplLibrary`, the command line and the agent tools
  carry `warnings`. `load()` already warned. They also appear if the index or the
  reference list is missing, so that the numbers cannot be checked, and a replay keeps them.
- **Chosen release.** With `version='ripl4'` or `'ripl3'`, `load()` reads only the tables
  of that release from a folder that holds both. It used to fill in absent tables, and
  added those that the release never had, such as the RIPL-4 level densities to RIPL-3.
  `RiplLibrary` already worked this way.
- **Missing level densities.** `get_total_density()` raises an error when the block of a
  parity could not be read. It used to count as zero.
- **Level schemes.** A scheme that lacks one of the gamma transitions announced in the
  file is left out with a warning, like a scheme that lacks levels.
- **Element files.** A level or level-density table with several elements cannot be
  saved as `z026.dat`, the name of the file for one element. Reopening such a folder
  listed the nuclides of the other elements twice.
- **Edited tables.** `set()`, `insert()`, `remove()` and `clear()` also change the
  stored fits of the experimental GDR and RIPL-3 resonance tables, so that exports and
  `save()` use the new values. Loading a GDR file again replaces the fits.
- **Damaged files.** In every table, a row with an unreadable value is left out
  whole, and a warning names the file and the number of rows. Some tables skipped
  such a row, or returned part of it, without telling the user. In others one row
  stopped the whole table from loading. A discrete level scheme with an unreadable
  line is left out and named. The rows under a damaged or missing heading no longer
  join the nuclide before it. The published RIPL-3 and RIPL-4 files give no such
  warning. A row that is missing altogether can be noticed only in tables that
  state their number of rows.
- `get_total_density()` raises a `ValueError` for a parity other than 1, -1 or
  `None`. It returned 0.0.
- `find_omp()`, `get_deformation()` and `get_deformations()` accept element
  symbols. `get_deformation()` lists the levels of the nuclide when the requested
  one is absent. `to_records('optical.rop2013')` works.
- Exported EGSM normalization factors give the element as `Z` and `symbol`
  instead of the text `<Element(z=11, symbol=Na, name=Sodium)>`.
- `python -m riplpy` runs the command line.
- `Nuclide()` raises a `ValueError` when its fields contradict each other, such
  as `Z=82, N=126, A=200`.
- `riplpy.levels.load()` and the other section loaders give a warning that names
  the tables they found no files for.
- `riplpy.load()` gives a warning when a folder holds files of both releases and
  no `version=` was passed. It combined them without saying so.
- The last row of a table file that is cut off is left out with a warning. A
  shortened number was read as a value.
- A `RIPL_LOCATION` that is not a directory gives a warning that names the folder
  used instead.
- `insert_level()` inserts in energy order and renumbers the gamma transitions
  and completeness limits, so each still refers to the same level.

### Files

- **Saving never damages an existing file.** `save()`, `to_csv()`, `to_json()` and
  `write_config_file()` write to a temporary file in the same folder, which takes
  the place of the old file only when all of it is on the disk. A full disk used
  to leave a shortened file, and an entry that cannot be written an incomplete one.
  Saving over a write-protected file raises an error. If the program is killed
  during a save, a file that ends in `.tmp` stays behind and can be deleted.
- **Damage that cannot be seen in a table is found.** A missing row, or a file cut
  exactly after a row, leaves a shorter table that reads without an error. Every file
  is now compared with the checksums of all published RIPL files, and a difference
  gives a warning with the number of lines. `save()` writes a checksum file,
  `<name>.sha256`, which protects saved tables in the same way. A file that fails the
  check is not overwritten. Missing files of a folder of tables are named, also when
  only one element is asked for.
- All warnings about damaged, missing or partly read files are a
  `riplpy.exceptions.DamagedFileWarning`, a kind of `MissingDataWarning`.
  `warnings.simplefilter('error', DamagedFileWarning)` stops at the first one.
- **`riplpy verify`** and `RiplLibrary.verify()` compare a whole RIPL installation with
  the published files of its release in about two seconds. A query compares its source
  file with the same release.
- **A save no longer rewrites the file.** `save()` keeps the layout of the file
  that the table was read from. An unchanged table is saved byte for byte as it
  was read, and an edit changes only the rows of the edited entries. Before, every
  save rewrote comments, spacing, number notation, element symbols and line ends:
  884 of 895 RIPL files came back different, although with the same values.
- Saving is up to six times faster. A Fortran record is formatted in one
  step, with the same text as the `fortranformat` package (version 2) gives, and
  the layouts a save compares are kept in memory. The largest RIPL-4 tables save
  in 0.06 to 0.25 s, or 0.1 to 0.45 s after an edit, instead of 0.3 to 2.2 s.
- An experimental GDR table with uncertainties saves an entry that was deleted
  from, or put into, `data` directly as `data` shows it. Before, a deleted fit
  was written again.
- **Rows that were left out are not deleted.** A table with damaged rows can no longer
  be saved over its own file, which would remove those rows. Save it under another name.
- Unpacked gamma archives are cached under the checksum of the archive. Two RIPL
  installations no longer share one cache entry. Each folder has a list of checksums.
  Folders left in the cache by earlier versions are not used and can be deleted.
- Saved EGSM and spin-dependent density tables use the published column
  positions. Earlier versions wrote wider columns that fixed-format readers
  would misread.
- Saved tables print element symbols in the RIPL columns: one-letter symbols
  start in the first one, and elements beyond 118 give the last two digits of Z.
- Saved strength files state the unit of their values, also available as
  `fE1_unit`.
- The wheel and the source archive contain the section guides.
- The source archive contains every helper module of the tests, so the tests can
  be run from it. Six test files could not be loaded before.
