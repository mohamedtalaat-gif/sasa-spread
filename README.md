# sasa-spread

A Python package and a command line that compute the solvent-accessible surface area (SASA) of a PDB or an mmCIF file and never print an area without what gives the number its meaning: the method, the probe radius, the number of points and rotations with the seed, the spread of the area over the rotations, and the name and the SHA-256 of the radius table. It reads the file with the strict reader of `structure-check`, takes no radius from a default (an element that the table does not hold is refused, it is not set to 1.7 Angstrom), and adds the areas in a way that does not depend on the order of the atoms. It runs offline and needs numpy and `structure-check`. I wrote it so that an area in a table or a figure can be reproduced, compared and challenged.

```bash
python -m sasa_spread tests/fixtures/valid/plain_01.pdb      # from a clone of this repository, Python 3.10 or later
```

```
tests/fixtures/valid/plain_01.pdb: 1651.60 A^2 (sampled, 16 rotations of 2000 points (seed 1), sd 0.92, sem 0.23), probe 1.4 A, radii bondi-mantina sha fc3a6a84253f, 134 atoms
  chain A: 1651.60 A^2, sd 0.92, 134 atoms
```

```bash
python -m sasa_spread --method exact tests/fixtures/valid/plain_01.pdb
```

```
tests/fixtures/valid/plain_01.pdb: 1651.3739 A^2 (exact), probe 1.4 A, radii bondi-mantina sha fc3a6a84253f, 134 atoms
  chain A: 1651.3739 A^2, 134 atoms
```

An element that the table does not hold is refused, and a radius that I give is part of the table and of its hash:

```bash
python -m sasa_spread tests/fixtures/hostile/no_radius_iron.pdb
```

```
tests/fixtures/hostile/no_radius_iron.pdb: refused, no-radius: An atom of the selection has no radius in the table.
  table: bondi-mantina
  atoms: 1
  examples: ['HEM FE FE (1 atoms)']
```

```bash
python -m sasa_spread --radius FE=2.0 tests/fixtures/hostile/no_radius_iron.pdb
```

```
tests/fixtures/hostile/no_radius_iron.pdb: 2664.36 A^2 (sampled, 16 rotations of 2000 points (seed 1), sd 1.15, sem 0.29), probe 1.4 A, radii bondi-mantina+FE=2.0 sha 1415474e3623, 271 atoms
  chain A: 2664.36 A^2, sd 1.15, 271 atoms
```

The exit status is 0 when every file is computed, 1 when any file is refused and 2 when a file cannot be read or an option is wrong. `pip install .` in a clone puts the command `sasa-spread` on the path, and it installs `structure-check` from its repository.

| Option | Meaning |
|---|---|
| `--method sampled` or `--method exact` | points on the spheres, with a spread (default), or the closed-form area, with none |
| `--probe R` | probe radius in Angstrom, 0 to 5 (default 1.4) |
| `--points N` | points on each sphere, 2000 to 100000 (default 2000) |
| `--rotations M` | rotations of the point set, 16 to 256 (default 16) |
| `--seed S` | seed of the rotations (default 1) |
| `--radii TABLE` | `bondi-mantina` (default) or `protor` |
| `--radius SPEC` | a radius given here, `EL=value` for an element or `RES:ATOM=value` for one atom of one residue, 0.5 to 5 Angstrom with at most four decimals; repeatable, for example `--radius FE=2.0` |
| `--model N` | the model to use (default: the first of the file) |
| `--altloc first` or `--altloc refuse` | keep the first alternate location of each residue (default), or refuse a file that has any |
| `--keep-hydrogens`, `--keep-waters` | keep what is removed by default |
| `--groups none`, `chain`, `residue` or `atom` | the sums to list (default `chain`) |
| `--preview` | allow fewer than 2000 points or 16 rotations; the line says PREVIEW and the report says `preview: true` |
| `--format pdb` or `--format mmcif` | read the file as that format; by default the first record decides |
| `--max-atoms N` | refuse a selection with more atoms than N (default 200000) |
| `--json` | print the whole report of each file as JSON instead of the lines above |
| `--version` | print the version |
| `-` as a file name | read standard input |

## From Python

```python
import sasa_spread

report = sasa_spread.compute_file("model.cif", method="exact", radius=["FE=2.0"])    # a dict, described below
if report["verdict"] == "computed":
    total = report["result"]["total"]          # {"value": ..., "exact": True}, or {"mean": ..., "sd": ..., "sem": ..., "rotations": 16, "points": 2000}

report = sasa_spread.compute(data)             # the same for bytes; a refusal is a report, never an exception
report, detail = sasa_spread.analyze(data)     # also the area of every atom: detail["atoms"], detail["areas"] (atoms by rotations)
```

`compute`, `compute_file` and `analyze` take `method`, `probe`, `points`, `rotations`, `seed`, `radii`, `radius`, `model`, `altloc`, `hydrogens`, `waters`, `groups`, `preview` and `limits`, with the values and the defaults of the table above. A wrong value is a refusal (`bad-option`), not an exception.

## What a number is

The area is the area of the surface that the centre of a rolling sphere of the probe radius traces around the selected atoms. For each atom it is the part of its sphere, of radius van der Waals radius plus probe radius, that lies outside the spheres of all the other selected atoms. The area of a chain or of a ligand is therefore the area it has in the presence of all the other selected atoms, and the areas of the chains of a complex add up to the area of the complex, not to the sum of the areas of the chains alone. The report says this in `quantity.definition`.

**Sampled** (the default). Each atom gets N points on its sphere (the golden spiral, the same formula as FreeSASA), and a point is exposed when it lies outside the sphere of every neighbour. The area of the atom is the exposed fraction times the area of its sphere. The point set is turned by M rotations drawn at random, uniformly on SO(3), from a seeded generator (a unit quaternion from four normal numbers, Box-Muller on `random.Random(seed)`). I turn the points, not the molecule. Each rotation gives one total, made with `math.fsum` so that the order of the atoms cannot show in the last digit. The mean of the M totals is the area, their standard deviation (with M minus 1) is the spread, and the standard error is the spread divided by the square root of M. Sums are written with four decimals. The arithmetic is element by element and no matrix product is used, so the numbers do not depend on the number of threads of numpy or on the library behind it.

The spread is the spread of the sampling and of nothing else. It says how far the area would move with another set of points. It does not say how far the area is from the true one when the radii, the probe or the structure are changed, and it does not make the area of a single atom reliable: an atom with few exposed points has an area whose spread is badly estimated (see Limits).

**Exact**. The free part of each sphere is found in closed form from the arcs on which it ends, by Stokes' theorem on the circles in which the neighbouring spheres cut the sphere, with no points and no seed. The report holds a value and no spread. A configuration for which the pole of the integral cannot be put at least 1e-7 radian from every circle is refused (`degenerate-geometry`). Sums are written with six decimals.

The exact mode is the one to use for a number that is to be compared with another program or a hand calculation. The sampled mode is the one to use to see how large the sampling error of a program such as FreeSASA is: with the same radii, probe and points, and no rotation, it gives the same areas as FreeSASA (see Tests).

## The radius tables

A table has a name, a version and a hash: the SHA-256 of its values as canonical JSON, including every radius given with `--radius`. The name, the version and the hash are in every report and in every line the command prints. Changing one radius, or adding one, changes the hash and the hash of the report.

| Table | Version | SHA-256 |
|---|---|---|
| `bondi-mantina` | 1 | `fc3a6a84253fbeb4145560c075ce0f50499337556344f3ceb55dd389f505de91` |
| `protor` | 1 | `e1b9489c5ea2e445d4d9a8ec50bb62ca69139cd08a4589c7a4240a3d82ba6809` |

`bondi-mantina` holds one radius for each of 18 elements, in Angstrom: H 1.20, D 1.20, C 1.70, N 1.55, O 1.52, F 1.47, P 1.80, S 1.80, Cl 1.75, Br 1.85, I 1.98, Na 2.27, Mg 1.73, K 2.75, Ca 2.31, Ni 1.63, Cu 1.40, Zn 1.39. The values are those of Bondi (J Phys Chem 68:441-451, 1964) and, for calcium, Mantina et al. (J Phys Chem A 113:5806-5812, 2009); deuterium takes the radius of hydrogen. It holds no radius for iron, manganese, cobalt or any other element not listed, and a run that meets one is refused with the residue name, the atom name and the element (`no-radius`) until a radius is given.

`protor` holds the ProtOr radii of Tsai, Taylor, Chothia and Gerstein (J Mol Biol 290:253-266, 1999) for the heavy atoms of the 20 standard residues and the terminal oxygen, by residue name and atom name (187 entries, seven different values from 1.42 to 1.88 Angstrom), as FreeSASA 2.2.1 assigns them. Every other atom takes its element radius from `bondi-mantina`, so the hetero atoms have the same radii in both tables. `scripts/make_protor_table.py` reads the values from FreeSASA and writes `sasa_spread/protor_data.py`; the values are in this repository and FreeSASA is not needed to run the tool.

Which radius an atom takes: a radius given for its residue and atom name, then one given for its element, then the table entry for its residue and atom name, then the table entry for its element. The report counts how many atoms took each (`radii.assigned_by`).

A heme iron shows why. No single van der Waals radius of iron is agreed (values from 2.0 to 2.44 Angstrom are in use), and I do not choose one, so the tool refuses until `--radius FE=2.0` or another value is given, and the value is then in the report and the hash (the first twelve digits of the hash of `bondi-mantina` with that radius are `1415474e3623` for 2.0, `40c7bee208eb` for 2.04 and `9b5caa978496` for 2.44). Of the 116 public structures below that were computed, going from 2.0 to 2.44 Angstrom changes the exact area of the whole structure by less than 0.001 Angstrom^2 in 102 and by more in 14, by at most 12.1 Angstrom^2, which is at most 0.019 per cent of the area.

## What is selected

In this order: the model (the first, or `--model`); hydrogen and deuterium atoms are removed (`--keep-hydrogens` keeps them); waters are removed (residue names HOH, WAT, H2O, DOD, TIP3 and SOL; `--keep-waters` keeps them); and of the alternate locations the first one listed for each residue is kept for every atom of that residue (`--altloc refuse` refuses the file instead). Every atom that is kept counts as a whole atom whatever its occupancy. The report holds how many atoms each step took out and the elements that are left. Two selected atoms closer than 0.1 Angstrom are refused (`atoms-coincide`), and the strict reader refuses heavy atoms closer than 0.5 Angstrom before that.

## The problems

A refused run gives no number. Its report holds the code, the sentence below and the values found (the option and the value, the atoms and the residue, atom and element names, the limit), and the command prints them and exits with 1. Eleven codes:

| Code | Sentence |
|---|---|
| `structure-refused` | The structure file was refused by the strict reader; its report is attached. |
| `bad-option` | An option has a value that is not allowed. |
| `model-not-found` | The model asked for is not in the file. |
| `altloc-present` | The structure has alternate locations and the option asks to refuse them. |
| `empty-selection` | No atom is left after the selection rules. |
| `no-radius` | An atom of the selection has no radius in the table. |
| `atoms-coincide` | Two atoms of the selection are closer than 0.1 Angstrom. |
| `too-many-atoms` | The selection has more atoms than the limit. |
| `too-many-groups` | The groups to list are more than the limit. |
| `too-much-work` | The work the run needs, counted from the contacts of the atoms, is more than the limit. |
| `degenerate-geometry` | The exact method met a configuration it cannot treat within its tolerance. |

The limits are 200000 atoms, 50000 groups, and work of 2e11 for the sampled mode (overlapping pairs times points times rotations) and 4e10 for the exact mode (the sum over atoms of the cube of the number of neighbours). The work is counted before any area is computed, and a run is refused and not cut. Raise a limit with `limits={...}` from Python or `--max-atoms` from the command line.

## The report

`compute` returns this dictionary, and `--json` prints it, with the keys sorted:

| Key | Content |
|---|---|
| `tool`, `verdict` | `sasa-spread`; `computed` or `refused` |
| `quantity` | the name, the unit (`A^2`) and the definition above |
| `parameters` | the method, probe, points, rotations, seed, the name of the point set and of the rotation law, the table, the radii given, model, alternate locations, hydrogens, waters, groups, preview, and the limits |
| `selection` | the model, the atoms in it, the atoms selected, what each step removed, the residues with alternate locations and the elements that are left |
| `radii` | the table, its version and SHA-256, the radii given, and how many atoms took each rule |
| `result` | the unit; `total` as `{"value", "exact"}` or `{"mean", "sd", "sem", "rotations", "points"}`; and `groups` with their `kind` and one item for each group (`id`, `atoms` and the same numbers) |
| `problems` | empty for a computed run; for a refusal the code, the sentence and the values found |
| `not_done` | what the tool never does, written next to what it did (below) |
| `structure_report` | when the reader refused the file, its own report |
| `provenance` | the next section |

What the tool does not do, in every report: it counts every selected atom as a whole atom whatever its occupancy; it places no hydrogen that the file does not hold; it adds no symmetry mate; it has no solvent model beyond a rolling sphere of one radius; and the surface is the accessible one, not the solvent-excluded one.

## The record of a run

`provenance` holds the SHA-256 and the size of the input, the format, the content hash and the version of the strict reader that accepted it and the hash of its rules, the SHA-256 of the radius table of the run, the SHA-256 of the rules of this tool and its version. The rules are everything that decides a number apart from the input, the options and the table: the quantity, the defaults, the bounds, the limits, the sentences, the names of waters and of hydrogen, the point set, the rotation law, the sum rule and the hash of each table (`sasa_spread/rules.py`). A change to any of them changes the hash, and a test pins its value so that such a change is made in the open. The report holds no date, no machine, no path and no platform on purpose, so the same file and the same options give the same bytes on any machine, in any working folder, with any hash seed and with any thread count of numpy.

## Tests

`python scripts/check_test_count.py tests` runs every test file and counts the functions named `test` in them. The count has to equal the number the runner reports as run and as passed (303 of 303). `unittest` alone accepts a test that never registers, for instance one in a class that is not a test case. A skipped test or an expected failure fails the check, and so does a count below a floor given with `--min`. The suite passes on Python 3.10, 3.11, 3.12 and 3.13.

- `test_accounting.py`: the count check described above, run on folders made for the purpose.
- `test_closed_forms.py`: the exact area against formulas on paper to a relative 1e-9: one sphere, two spheres (both caps, in any direction, touching, one inside the other, equal radii), the zone of the middle sphere of three in a line, six caps around one; the sampled area agrees within three spreads.
- `test_numerical_reference.py`: the exact area against an integration that I wrote separately, in latitude slices, on small, dense, loose and mixed-radius clusters of random spheres. They agree to 3e-7 of the area of the sphere, which is the accuracy of the slicing and not of the exact mode.
- `test_exact_stress.py`: lattices whose circles meet in fours and in sixes, spheres that touch exactly, neighbours at nested distances, on a ring, on both poles and the equator, one large sphere with many small ones on it, spheres almost covered and just not inside another, a tetrahedron, and a refusal for a pole that cannot be placed.
- `test_freesasa.py` and `tests/reference/freesasa.json`: 52 cases computed by FreeSASA 2.2.1 with the same radii, probe and golden-spiral points, and no rotation: the 32 valid files with the default settings, ten of them with `protor`, and ten with a probe of 1.0 Angstrom and 500 points (a preview). With the identity as the rotation the counts of exposed points are those of FreeSASA, so the totals and every atom must agree to one part in 10^5, and I measured that they agree exactly. `scripts/make_reference_values.py` writes the file and the version into it; the tests do not need FreeSASA.
- `test_sampled.py`: the points lie on the sphere and follow the formula, the matrices are proper rotations, the same seed gives the same matrices and the first ones do not depend on how many are asked for, the matrix of the first rotation of seed 1 is pinned, the counts equal a plain loop over points and neighbours, the spread is taken with M minus 1 and shrinks with the number of points, the sampled mean lies within its spread of the exact value for every fixture, many rotations bring the mean to the exact value, fewer than 2000 points or 16 rotations are refused and with `--preview` allowed and marked, a sum of areas that a plain sum would get wrong is exact, and the total does not depend on the order of the atoms at all.
- `test_geometry.py`, `test_select.py`, `test_radii.py`: the neighbour search against a plain double loop (dense, sparse, flat, in a line, with negative and large coordinates, touching and overlapping spheres), the selection steps and their counts, which rule takes an atom first, the radius tables, the overrides and their precedence, the pinned hash of each table, and a changed table that changes the hash and the hash of the report.
- `test_invariance.py`: a shift, a quarter turn and a reflection leave the exact area, any turn of the molecule changes the sampled area by no more than its spread, the order of the atoms, the chain names, the serial numbers and the format (PDB or mmCIF) change nothing and the area of every atom follows the atom, the size of the working arrays changes nothing, and the thread count of numpy (1, 2, 7), the hash seed of the interpreter and a second run give the same bytes.
- `test_provenance.py`: the hash and the size of the input, the hash of the rules (pinned), the version in the package, the metadata and the command, every setting in the report, no date, platform, user or path in a report (also a refused one), the canonical form, and the areas of five files pinned to a relative 1e-9 so that another machine has to give the same numbers.
- `test_hostile.py` and `tests/fixtures/hostile/`: 21 files that are refused or are limits (not a structure, binary, empty, truncated, a coordinate that is not a number, mixed line endings, a clash, an element without a radius for iron, platinum and selenium, only water, only hydrogen, hydrogens that coincide, a model that is not there, alternate locations to be refused, one atom, spheres inside spheres, too many atoms, groups and work), each with the code that `expected.json` names, and every code of the closed list produced by some input, a seeded fuzz of 400 damaged copies of valid files that must be refused with a code of the closed list or give a possible area, and the limits of atoms, groups and work at exactly their value. No report holds a path or an exception text.
- `test_cli.py`: the exit codes, that the line always names the method, the spread, the probe, the table and its hash, that its numbers are the report's, the groups, the lines of a refusal, `--json`, `--preview`, and `--version`.
- `test_rules.py`, `test_fixtures.py`: every default is inside its bounds and the minimums are 2000 points and 16 rotations, the list of codes is closed and every code has a sentence, and the 32 valid files and the hostile files on disk equal what `scripts/make_fixtures.py` writes, byte for byte, and are the ones the reference file of FreeSASA belongs to.
- `test_budget.py`: a sampled run of 838 atoms takes 2.6 s and the test allows 40 s, an exact one 0.6 s (20 s), a unit of work takes 2.6e-9 s for the sampled mode (the test allows 3e-8) and 1.1e-8 s for the exact mode (1.5e-7), the time per atom grows by a factor of 1.2 from 400 to 838 atoms (limit 3), the peak memory is 45 MB (limit 250), a report with a line for every atom is 66 bytes an atom (limit 120), and one without groups is under 4 KB. Measured on one Mac with Python 3.10 and nothing else running.
- `test_readme.py`: the tables above are the code's, and the counts, the hashes and the version named in this file are the real ones.

To see whether the tests would notice a mistake, I changed the package in 156 ways by hand (a default, a limit, a bound, a radius, a hash, a sign in the rotation matrix, a comparison made inclusive, a cell of the neighbour search left out, a plain sum instead of the exact one, a code that gives the wrong exit status) and ran the tests, all but the budget and this file, on each copy. `scripts/fault_exercise.py` holds the list and runs it. The first run caught 144 of the 156. For the seven that could change a result (a plain sum in two places where the sum has to be exact, an override such as `FE=1.5.5` that raised an error, a text given for the list of radii, an extra field in the selection, chain names turned to lower case, and the keys of `--json` not sorted) I added tests, and 151 of the 156 are caught now. The five that remain did not change an area in anything I tried, and I take them to be equivalent: a sphere that touches a larger one from inside is covered whether it is taken as inside or as cut (the angle of the cap is then 180 degrees); a sphere that lies inside the one being measured is not taken out of its neighbours, and its cap has the angle 0 and removes nothing (the search only gets slower); two circles that touch have a vertex at the touching point, which splits an arc in two arcs of the same integral; the pole chosen for the integral by its largest distance from the farthest circle and not from the nearest gave the same area in 4000 random sets of caps in which a cap centre lay on a circle and in three sets of two caps with the pole on the circle; and the test for a finite probe is also made by the test of its range, which refuses not-a-number and infinity.

## Limits

- The spread is the spread of the sampling only. With 2000 points and 16 rotations it was between 0.009 and 0.037 per cent of the area for the real structures below (median 0.022), a standard error of 1.3 Angstrom^2 at the median and 3.1 at most. It does not cover the choice of radii, the probe, the model, the alternate locations or the structure itself, and the report says so in `not_done`.
- The spread of the area of one atom is not to be trusted. For the 393073 atoms of the real structures, the difference between the sampled mean and the exact area, divided by the standard error, had a standard deviation of 1.06 (1.02 to 1.11 for each structure) but reached 9.1, and the largest value of each structure had a median of 4.8, because an atom with few exposed points has few points to estimate its spread from. For the area of single atoms use the exact mode. For a total the same ratio had a mean of -0.03 and a standard deviation of 0.97, and none of the 116 was beyond 3 (the largest was 2.87).
- I compared it with FreeSASA only. With its radii, probe and points, and no rotation, the areas are the same atom by atom for the 52 cases of the tests and for the 116 real structures. I did not compare with PyMOL, Biopython, NACCESS or any other program, and where another program takes other points, other radii or a rolling sphere with another definition, the areas differ by more than a spread.
- The exact mode has its own limit: a configuration whose poles all lie within 1e-7 radian of a circle is refused. None of the 116 real structures and none of the random clusters of the tests met it.
- It is strict, and that refuses what the reader refuses (see `structure-check`). It reads one file at a time, whole, and refuses a selection of more than 200000 atoms unless the limit is raised.
- I read the 130 mmCIF entries of the RCSB PDB that I had on disk, read only. The reader accepted all 130. With `--radius FE=2.0`, 116 were computed and 14 were refused with `no-radius`, because each holds one atom of ruthenium or of iridium; none of the 130 was refused for another reason. The 116 hold between 3163 and 15093 atoms after the selection (median 3767, 393073 in all); 70 hold waters (5565 atoms removed in all), 74 hold alternate locations (2110 atoms removed), and none holds hydrogens. For each I computed the exact area and the sampled one, and the sampled one again with the identity as the only rotation against FreeSASA with the same radii: the difference is 0, for the total and for every atom.
- Time and memory, on one core of one Mac with Python 3.10: 838 atoms take 2.6 s sampled and 0.6 s exact; 3163 atoms (9MS1) 10 s and 2.4 s; 15093 atoms (4K9W) 52 s and 14 s. A unit of work, as counted for the limits, takes 2.6e-9 s sampled and 1.1e-8 s exact, so a run at the limit takes under ten minutes. The peak memory is 45 MB for 838 atoms, because the working arrays are cut in pieces of 50000 elements. A report with one line for every atom is 66 bytes an atom, and one without groups is under 4 KB.
- The same input and options gave the same report hash and, for the exact mode, bitwise the same areas with five interpreters on the one Mac (Python 3.10.20 with numpy 1.26.4, 3.11.9, 3.11.16 and 3.13.13 with numpy 2.4.6, and 3.12.15 with numpy 2.5.4), for seven files. I ran the tests on a Mac only. The CI runs them on Linux with Python 3.10, 3.12 and 3.13, and `test_provenance.py` holds the areas of five files that every machine has to give to a relative 1e-9. I did not run them on Windows.

## Data and credits

The structures in the tests are made up (`tests/synth.py`): peptides, ligands, waters, hydrogens, alternate locations, a heme-like group with an iron and a second chain, placed on a grid with seeded jitter so that no two atoms are closer than the reader allows. They are not real structures and say so in their headers. The files in `tests/fixtures/` come from them through `scripts/make_fixtures.py`. The real files named under Limits were read from my disk, read only, and are not in this repository.

The reference values were computed with FreeSASA 2.2.1 (MIT licence; Mitternacht, F1000Research 5:189, 2016), whose Shrake and Rupley algorithm, golden-spiral points and ProtOr classifier I compare with and read the ProtOr values from. The radii are those of Bondi (J Phys Chem 68:441-451, 1964), Mantina et al. (J Phys Chem A 113:5806-5812, 2009) and Tsai, Taylor, Chothia and Gerstein (J Mol Biol 290:253-266, 1999). The method of sampling is that of Shrake and Rupley (J Mol Biol 79:351-371, 1973). The file is read with `structure-check` of the same author. I wrote the code for the structure checks of BrainPermit (Gabr Lab, Columbia University) and took no code from other tools.

## Licence

MIT. See `LICENSE`.
