# Cactus Membrane Sorting

Extract the nearest lipids in each bilayer leaflet from a molecular dynamics trajectory. For every frame, `sort_membrane` ranks lipids by their 3D distance to the geometric center of a reference group and writes the selected residues to multi-model PDB files.

[Build](#build) · [Prepare inputs](#prepare-inputs) · [Run](#run) · [Output files](#output-files) · [Citation](#citation)

## Build

On Debian or Ubuntu, run these commands from the repository root. The [installer](install_lib.sh) unpacks [library.zip](library.zip), builds **libxdrfile** and **libgmxfort**, and uses `sudo` to install both under `/usr/local`.

```bash
sudo apt install build-essential gfortran cmake unzip
bash install_lib.sh
make
./sort_membrane --help
```

If both libraries are already installed under the paths in the [makefile](makefile), start with `make`. The executable runs directly from the repository. To install it in `/usr/local/bin`, run `sudo make install`.

## Prepare inputs

- **Structure and trajectory** — Use a PDB structure and an XTC or multi-model PDB trajectory with the same atom count and order. For PDB trajectories, use `ATOM` records and include a `CRYST1` box in each frame.
- **Bilayer geometry** — Align the membrane normal with the *z* axis and keep the bilayer centered in an orthorhombic box. Keep the reference group whole across periodic boundaries so its geometric center is meaningful.
- **Residues** — Use unique residue numbers across chains. Include the reference and target lipids, with one selected marker atom per lipid. Remove solvent, ions and unrelated residues from both inputs.

## Run

To extract the nearest 10 and 32 lipids **per leaflet**, use phosphate atoms (`P`) as lipid markers and protein alpha carbons (`CA`) as the reference group.

```bash
./sort_membrane -s structure.pdb -f trajectory.xtc \
  -sel P -ref CA -partitions 10,32 -o shell
```

| Argument | Meaning |
| --- | --- |
| `-s` | PDB structure supplying atom names and residue numbers |
| `-f` | Trajectory ending in `.xtc` or `.pdb` |
| `-sel` | Exact lipid marker atom name |
| `-ref` | Exact atom name defining the reference group |
| `-partitions` | Comma-separated residue counts per leaflet, without spaces |
| `-o` | Output prefix, optionally including an existing directory |
| `-sep` | Optional. Write upper and lower leaflets separately |
| `-h`, `--help` | Show command-line help and exit |

## Output files

Each count starts at the nearest lipid. Within a frame, the first 10 lipids in each leaflet also belong to that leaflet’s set of 32. Membership can change between frames.

| Count per leaflet | Default output | With `-sep` |
| --- | --- | --- |
| 10 | `shell_Combined_L10.pdb` | `shell_Upper_L10.pdb` and `shell_Lower_L10.pdb` |
| 32 | `shell_Combined_L32.pdb` | `shell_Upper_L32.pdb` and `shell_Lower_L32.pdb` |

A combined file for 10 lipids per leaflet contains up to 20 lipid residues per frame. Each frame occupies one `MODEL` block.

> [!IMPORTANT]
> The program appends to existing PDB files. Use a fresh output prefix for each independent run.

### How lipids are ranked

For each frame, the [Fortran implementation](sort_membrane.f90) splits the leaflets at the mean *z* coordinate of the marker atoms. Markers at or above the mean belong to the upper leaflet. Residues containing a reference atom are excluded from the output.

The program then ranks each leaflet independently using periodic distances from the marker atoms to the reference center. For an extended protein, the lipids closest to its center can differ from those closest to its surface.

## Citation

If you use this software in a publication, cite **Stochastic Cactus, *Cactus Membrane Sorting*** and include the commit you used. See [CITATION.cff](CITATION.cff) for citation metadata.

### Trajectory I/O and attribution

The bundled [libgmxfort 0.4.4](https://github.com/wesbarnett/libgmxfort) by James W. Barnett provides the Fortran interface to [libxdrfile 2.1.2](https://github.com/wesbarnett/libxdrfile). This fork includes XDR code by Erik Lindahl and David van der Spoel and frame-seeking routines from MDAnalysis.

The MDAnalysis contributors request the following citation for published work using those routines.

> Michaud-Agrawal N, Denning EJ, Woolf TB, Beckstein O (2011). [MDAnalysis: A toolkit for the analysis of molecular dynamics simulations](https://doi.org/10.1002/jcc.21787). *Journal of Computational Chemistry* **32**, 2319–2327.

## License

[GNU General Public License v2.0](LICENSE)

The dependencies in [library.zip](library.zip) retain their own license files and source notices. Both packages include the GPLv2 text. The libgmxfort README and the MDAnalysis routines permit GPLv2 or later. The core XDR files carry BSD 2-Clause notices, and the fallback implementation in `libxdrfile-master/src/xdrfile.c` includes a separate Sun RPC notice.
