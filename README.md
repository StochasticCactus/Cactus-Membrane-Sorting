#  Cactus Membrane Sorting

**Cactus Membrane Sorting** is a Fortran program designed for analyzing membrane–protein systems in molecular dynamics (MD) simulations.
It partitions lipids in a bilayer based on their distance to a reference (e.g., protein) and outputs PDB files containing subsets of lipids sorted by proximity to the protein in each leaflet.

---

## Features

* Reads PDB structures and multi-frame trajectories.
* Identifies lipid leaflets (upper/lower) based on atom coordinates.
* Filters out protein residues from the analysis.
* Calculates per-lipid distances to a reference atom group (e.g., protein Cα atoms).
* Sorts lipids by distance and outputs partitions of arbitrary sizes.
* Compatible with **GROMACS**-generated PDB/trajectory data.
* Simple Fortran implementation with minimal dependencies.

---

## Dependencies

This program depends on two external libraries for trajectory I/O support:

* **libxdrfile** – GROMACS XDR file I/O
* **libgmxfort** – Fortran bindings for GROMACS trajectory formats

Both are included in the `library.zip` archive.

---

## ⚙️  Installation Instructions

You can use the following steps (or script) to install the required libraries and compile the program.

### 1. Unpack and install dependencies

```bash
unzip library.zip

# ===== Install libxdrfile =====
cd library/libxdrfile-master/
mkdir build && cd build
cmake .. -DCMAKE_INSTALL_PREFIX=/usr/local
make
sudo make install
cd ../../..

# ===== Install libgmxfort =====
cd library/libgmxfort-master/
mkdir build && cd build
cmake .. -DCMAKE_INSTALL_PREFIX=/usr/local
make
sudo make install
cd ../../..

sudo ldconfig
```

---

### 2. Compile the program

Save the following **Makefile** to your working directory:

```makefile
# Compiler
FC = gfortran

# Flags
FFLAGS = -O2 -g
DEFINES = -DCART
INCLUDES = -I/usr/local/include/
LIBS_PATH = -L/usr/local/lib
LIBS = -lgmxfort

# Output
TARGET = sort_membrane

# Source files
MAIN_SRC = sort_membrane.f90
SRC = $(MAIN_SRC)

# Object files
OBJS = $(SRC:.f90=.o)

# Build rule
$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) $(DEFINES) $(LIBS_PATH) $(OBJS) $(LIBS) -o $(TARGET)

# Rule to compile Fortran files to object files
%.o: %.f90
	$(FC) $(FFLAGS) $(DEFINES) $(INCLUDES) -c $< -o $@

# Clean rule
clean:
	rm -f $(TARGET) $(OBJS) *.mod

# Install rule (optional)
install: $(TARGET)
	cp $(TARGET) /usr/local/bin/

.PHONY: clean install
```

Then run:

```bash
make
sudo make install  # optional
```

This produces the executable **`sort_membrane`**.

---

## Usage

### Command-Line Syntax

```bash
sort_membrane -f <trajectory> -s <structure> -sel <atom> -ref <atom> -partitions <n1,n2,n3,...> -o <output_prefix>
```

### Options

| Flag          | Description                                                      | Example         |
| ------------- | ---------------------------------------------------------------- | --------------- |
| `-f`          | Trajectory file (`.pdb` or `.xtc`)                               | `traj.pdb`      |
| `-s`          | Structure file (`.pdb`)                                          | `structure.pdb` |
| `-sel`        | Lipid headgroup atom name                                        | `P`             |
| `-ref`        | Reference atom for distance center (e.g., protein backbone atom) | `CA`            |
| `-partitions` | Comma-separated list of partition sizes (in number of residues)  | `10,32,64`      |
| `-o`          | Output prefix                                                    | `sorted_lipids` |
| `-h, --help`  | Display help message                                             |                 |

---

### Example

```bash
./sort_membrane \
  -f trajectory.pdb \
  -s structure.pdb \
  -sel P \
  -ref CA \
  -partitions 10,32,64 \
  -o output/partition
```

This will:

1. Load the structure and trajectory files.
2. Identify lipid leaflets based on the `P` atom.
3. Compute lipid distances from the protein (based on `CA` atoms).
4. Output partitioned PDB files like:

   * `partition_Upper_L10.pdb`
   * `partition_Lower_L10.pdb`
   * `partition_Upper_L32.pdb`
   * `partition_Lower_L32.pdb`
   * etc.

Each frame in the trajectory will appear as a separate `MODEL` entry in the output.

---

## 📄 Output Files

Each output `.pdb` contains:

* Lipids belonging to either the upper or lower leaflet.
* Only the first *N* residues sorted by distance to the reference.
* Multiple models (frames) appended for the full trajectory.

---

## 🧪 Developer Notes

* The program is written in standard **Fortran 90** and modularized via `module tools`.
* Uses manual PDB parsing (no external dependency for basic operations).
* Periodic boundary conditions are handled in `PBCdistance()`.
* Distance sorting and leaflet identification are fully self-contained.

---

## Internal Workflow Summary

1. **Load structure (`load_pdb_structure`)**

   * Reads atoms, residues, and coordinates.
2. **Iterate over trajectory frames**

   * Updates coordinates and box dimensions.
3. **Compute reference center (`geometric_center`)**
4. **Determine leaflet membership (`sort_heads`)**
5. **Separate upper/lower leaflets (`sort_lipids_by_leaflet`)**
6. **Filter out protein residues**
7. **Compute per-residue distances (`PBCdistance`)**
8. **Sort by distance (`sort_lipids_by_distance`)**
9. **Write sorted subsets (`write_partition_by_residues`)**

---

## ‍ 🔬 Citation and Acknowledgment

If you use this tool in a publication, please cite:

> *Cactus Membrane Sorting (Fortran) — developed by Stochastic Cactus*
> Based on GROMACS Fortran interfaces (`libgmxfort` and `libxdrfile`).

---

## 🛠 Troubleshooting

* **`Error opening PDB file`** → Check your input path and file permissions.
* **`Undefined reference to gmxfort`** → Ensure `/usr/local/lib` is in your library path and rerun `sudo ldconfig`.
* **`Segmentation fault`** → Verify that `-sel` and `-ref` atoms actually exist in your structure.

---

## 📚 License

This project is licensed under the GNU General Public License v3.0 (GPL-3.0).
You are free to:
Use this software for any purpose, including commercial and academic use.
Modify and redistribute it under the same license.
Share your modifications, provided that the resulting work is also distributed under the GPL-3.0 terms.
Under this license:
Any derivative work must remain open-source and retain this license.
You must include the original copyright notice and license text.
The software is provided “as-is” without warranty of any kind.

---

## Citation

If you use this tool in a publication, please cite:
Cactus Membrane Sorting (Fortran) — developed by Stochastic Cactus
Based on GROMACS Fortran interfaces (libgmxfort and libxdrfile).
If this program has been useful to your research, please cite this repository to support its continued development and visibility.

---
