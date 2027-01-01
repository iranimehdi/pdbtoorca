# PDBtoORCA

**PDBtoORCA** sets up multiscale **QM/MM**, **QM1/QM2** and **QM1/QM2/MM** calculations for the ORCA quantum chemistry program, starting from a PDB file. It is an interactive command-line program for Windows, Linux and macOS and needs no installation of Python.

Current version: **1.1.0** · [Download](https://github.com/iranimehdi/pdbtoorca/releases/latest) · [Release notes](https://github.com/iranimehdi/pdbtoorca/releases)

## Overview

In ORCA's multiscale approach the system is divided into a **QM region** and an **MM region**. The MM region is divided further into **active** atoms, which are optimized together with the QM region, and **non-active** atoms, which are kept fixed. A shell of non-active atoms around the active region (the *extension shell*) is also included in the geometry optimization with constrained positions, so that the optimizer has the information it needs for the atoms at the border. These regions are described in the [multiscale chapter of the ORCA manual](https://orca-manual.mpi-muelheim.mpg.de/contents/multiscalesimulations/qmmm-general.html).

Listing the atoms of these regions by hand is tedious and error-prone. PDBtoORCA does it for you: you give the QM atoms in a small text file and the thickness of each region, and the program selects the atoms (or whole residues) within that distance, writes the ORCA input file, and writes PDB files of every region so that you can inspect them in a molecular viewer.

## Commands

| Command | What it does |
| --- | --- |
| `orcapdb` | Converts the PDB file to the format used for ORCA (ATOM/HETATM records only, occupancy and B-factor set to 0.00). |
| `qmmm` | Sets up a QM/MM calculation. |
| `qmqm2` | Sets up a two-layer QM1/QM2 calculation (for example QM/XTB). |
| `qmqm2mm` | Sets up a three-layer QM1/QM2/MM calculation. |
| `q` | Quits the program. |

Pressing Enter at the command prompt shows this list.

## Download

Download the file for your system from the [latest release](https://github.com/iranimehdi/pdbtoorca/releases/latest). The version number is part of the file name.

| System | File |
| --- | --- |
| Windows (64-bit) | `pdbtoorca-1.1.0-windows-x86_64.exe` |
| Linux, Intel/AMD (x86_64) | `pdbtoorca-1.1.0-linux-x86_64` |
| Linux, 64-bit ARM (aarch64) | `pdbtoorca-1.1.0-linux-aarch64` |
| macOS, Apple silicon (M1 and later) | `pdbtoorca-1.1.0-macos-arm64` |
| macOS, Intel | `pdbtoorca-1.1.0-macos-x86_64` |

Each release also contains `SHA256SUMS.txt`, with which you can check your download.

### Windows

Put the `.exe` file in the folder that contains your PDB file and double-click it, or start it from a Command Prompt opened in that folder:

```
pdbtoorca-1.1.0-windows-x86_64.exe
```

The first time, Windows may show "Windows protected your PC". Choose **More info** and then **Run anyway**.

### Linux

```bash
chmod +x pdbtoorca-1.1.0-linux-x86_64
./pdbtoorca-1.1.0-linux-x86_64
```

To start it from any folder as `pdbtoorca`, move it to a folder that is on your `PATH`:

```bash
mkdir -p ~/bin
mv pdbtoorca-1.1.0-linux-x86_64 ~/bin/pdbtoorca
```

Which file you need depends on the processor: `uname -m` prints `x86_64` on Intel/AMD machines and `aarch64` on 64-bit ARM machines.

- **`linux-x86_64`** runs on every distribution (RHEL, Rocky Linux, AlmaLinux, CentOS, Ubuntu, Debian, SUSE, Arch, Alpine and others), old or new. It carries its own system libraries and uses none of the computer's. It needs Linux kernel 3.2 or later.
- **`linux-aarch64`** needs glibc 2.28 or later (RHEL, Rocky Linux and AlmaLinux 8 or later, Ubuntu 20.04 or later, Debian 10 or later).

Both files unpack themselves into the temporary folder when they start. If programs are not allowed to run from `/tmp` on your system (as on some clusters), point them to another folder:

```bash
mkdir -p ~/tmp
TMPDIR=~/tmp ./pdbtoorca-1.1.0-linux-x86_64
```

### macOS

```bash
chmod +x pdbtoorca-1.1.0-macos-arm64
./pdbtoorca-1.1.0-macos-arm64
```

If macOS refuses to open the file because it was downloaded from the internet, remove the quarantine flag once:

```bash
xattr -d com.apple.quarantine pdbtoorca-1.1.0-macos-arm64
```

### Checking the version

```bash
pdbtoorca --version
```

The version is also shown in the banner when the program starts and in the first lines of every ORCA input file it writes.

## What you need

- **A PDB file** of the system. Atoms are selected by the atom numbers of this file (columns 7 to 11), which must be unique. Files with more than 99,999 atoms are not supported.
- **A selection file** with the atom numbers of the QM region (QM1 region for `qmqm2` and `qmqm2mm`). Its default name is `s1`. Each line holds one atom number or one range; several entries on a line are separated by commas:

  ```
  1662-1672
  3128-3207
  4410, 4415
  ```

  Link atoms are not listed: ORCA places the junctions itself.
- For `qmmm` and `qmqm2mm`, **the force-field file in ORCA format** (default name `prmtop.ORCAFF.prms`). It is made with ORCA's `orca_mm` tool, for example `orca_mm -convff -AMBER prmtop` for an AMBER topology.

## Using the program

Start the program in the folder that contains these files. It shows a summary of the PDB file (atoms, amino acids, water molecules, hetero groups) and then waits for a command. Questions that have a default show it in parentheses; press Enter to accept it.

### QM/MM (`qmmm`)

The program asks for:

1. Where the regions are written: in the ORCA input file (`o`, default) or in the occupancy and B-factor columns of a PDB file (`p`).
2. The selection file with the QM atoms.
3. The thickness of the active region around the QM region (default 6.0 Å), and whether it consists of the atoms within that distance (`a`) or of whole residues with at least one atom within it (`g`, default).
4. How the extension shell is chosen:
   1. no extension shell;
   2. only atoms bonded covalently to active atoms;
   3. ORCA's default distance criterion (sum of the VDW radii plus `Dist_AtomsAroundOpt`);
   4. a shell chosen by PDBtoORCA: all non-active atoms (or residues) within a given distance of the active region (default 20.0 Å).
5. The name of the ORCA input file, the level of theory (default `RIJCOSX TPSSh def2-SVP def2/J D3BJ TIGHTSCF Opt`), the force-field file, an optional distance scan, the number of CPU cores, and the charge and multiplicity of the QM region.

### QM1/QM2 (`qmqm2`) and QM1/QM2/MM (`qmqm2mm`)

Both commands ask for the selection file with the QM1 atoms and for the thickness of the QM2 region around it (default 3.0 Å; atoms or whole residues). The QM2 method is XTB by default; another built-in method (for example `HF-3c`) or, by answering `QM2`, your own functional and basis set can be chosen. The charge and multiplicity are asked for the QM1+QM2 system and for the QM1 region.

`qmqm2mm` additionally asks for the MM-active region around the QM2 region (default 6.0 Å), the extension shell (the same four options as above) and the force-field file.

In a `qmqm2` calculation the coordinate file (`inp_qm1qm2.pdb`) contains only the QM1 and QM2 atoms, and the atoms in the input file are numbered accordingly.

### Files written

| Command | ORCA input | Coordinate file used by the input | Other PDB files, for inspection |
| --- | --- | --- | --- |
| `orcapdb` | – | – | the converted PDB file |
| `qmmm`, regions in the input (`o`) | `qmmm.inp` | `orcapdb.pdb` | `QM.pdb`, `QM-MMactive.pdb`, `QM-MMactive-fixed.pdb` (option 4) |
| `qmmm`, regions in a PDB file (`p`) | `qmmm.inp` | `out_pdb_ORCA_QMMM.pdb` (QM atoms flagged in the occupancy column, active atoms in the B-factor column) | – |
| `qmqm2` | `qm1qm2.inp` | `inp_qm1qm2.pdb` | `QM1.pdb` |
| `qmqm2mm` | `qmqm2mm.inp` | your PDB file | `QM1.pdb`, `QM1-QM2.pdb`, `QM1-QM2-MMactive.pdb`, `QM1-QM2-MMactive-MMfixed.pdb` (option 4) |

The names of the input files and of `out_pdb_ORCA_QMMM.pdb` are defaults and can be changed when the program asks. All files are written to the folder in which the program was started; existing files with the same names are overwritten.

### Atom numbering

ORCA numbers the atoms by their position in the coordinate file, starting from 0, whereas PDB atom numbers start from 1. You always give PDB atom numbers; PDBtoORCA converts them. If the atom numbers of your file do not run consecutively from 1 (for example because a `TER` record takes a number), the program says so and converts them by position.

## Related program

Cleaning and preparing a PDB file before the set-up (choosing chains, treating hetero groups and missing atoms, assigning protonation states, and so on) is the task of the companion program [ProteinSetup](https://github.com/iranimehdi/proteinsetup).

## Citation

PDBtoORCA is free for academic use. If you use it in your research, please cite:

> Haji Dehabadi, M.; Saidi, H.; Zafari, F.; Irani, M. *Sci. Rep.* **2024**, *14* (1), 16791.
> DOI: [10.1038/s41598-024-67468-x](https://doi.org/10.1038/s41598-024-67468-x)

## Contact

Developed by Dr. Mehdi Irani and Dr. Maryam Haji Dehabadi.

Dr. Mehdi Irani — [m.irani@uok.ac.ir](mailto:m.irani@uok.ac.ir)
Website: [https://prof.uok.ac.ir/m.irani/index.htm](https://prof.uok.ac.ir/m.irani/index.htm)
