---
name: scnet-qe-neb-workflow
description: >
  Quantum ESPRESSO NEB (Nudged Elastic Band) workflow on SCNet HPC clusters.
  Covers endpoint validation, input generation (SUPERCARD format), multi-cluster
  submission (SLURM/PBS), collision detection, SCF convergence troubleshooting,
  and cross-cluster migration. Tested on SCNet clusters 1-3 with QE 6.8/7.0.
tags: [qe, neb, scnet, hpc, first-principles, transition-state, dft]
version: 1.0.0
created: 2026-07-26
---

# QE NEB Workflow on SCNet HPC Clusters

> Complete guide for running Quantum ESPRESSO NEB calculations on SCNet supercomputing platforms.
> Covers endpoint validation, input generation, cluster submission, and troubleshooting.

---

## A. NEB Methodology Overview

### A1. When to Use NEB

NEB finds the Minimum Energy Path (MEP) and transition state between two known structures (IS and FS).

| Factor | Favors NEB | Consider Alternatives |
|--------|-----------|----------------------|
| System type | Bulk, <100 atoms | Slab with vacuum >5 Å |
| Migration type | Simple ion hopping | Atom exchange (two atoms swap) |
| Known path | Clear IS→FS | Uncertain pathway |
| Previous attempts | First try | >3 failed attempts |
| Wall time available | >48h continuous | Can run independent jobs |

**Rule of thumb**: If atom count >120 AND vacuum layer exists, consider rigid lattice scan first.

### A2. Endpoint Validation (Critical!)

Before any NEB, validate IS and FS:

```python
from ase.io import read
import numpy as np

# Cell consistency: must match within 0.1 Å
is_cell = np.array(read('IS.cif').cell.lengths())
fs_cell = np.array(read('FS.cif').cell.lengths())
diff = np.abs(is_cell - fs_cell)
assert np.all(diff < 0.1), f"Cell mismatch: {diff}"

# Atom count must be identical
is_atoms = read('IS.cif')
fs_atoms = read('FS.cif')
assert len(is_atoms) == len(fs_atoms), "Atom count mismatch"

# Migration distance > 0.5 Å
from ase.geometry import distance
for i, (a, b) in enumerate(zip(is_atoms, fs_atoms)):
    d = distance(a, b)
    if d > 0.5:
        print(f"Atom {i} ({a.symbol}): {d:.3f} Å migration")
```

### A3. Atom Sorting (Key to NEB Success)

NEB requires **every image to have the same atom index mapping to the same physical atom**. For atom-exchange paths (e.g., Sr↔Mg swap), simple sorting by element+z fails. Use nearest-neighbor matching:

```python
from ase.geometry import distance

def match_atoms_by_proximity(is_atoms, fs_atoms):
    """Match IS and FS atoms by element + proximity."""
    matched_is, matched_fs = [], []
    used = set()
    
    for a in is_atoms:
        candidates = [(j, b) for j, b in enumerate(fs_atoms) 
                      if b.symbol == a.symbol and j not in used]
        best_j, best_b = min(candidates, 
                             key=lambda x: distance(a, x[1]))
        matched_is.append(a)
        matched_fs.append(best_b)
        used.add(best_j)
    
    return matched_is, matched_fs
```

### A4. Intermediate Image Collision Detection

Check all images for overlapping atoms before submission:

```python
import re, math, numpy as np

def detect_collisions(neb_input, threshold=0.65):
    """Detect atom pairs closer than threshold (Å) in NEB images."""
    with open(neb_input) as f:
        content = f.read()
    
    # Parse image blocks from SUPERCARD format
    blocks = re.findall(
        r'(?:FIRST_IMAGE|INTERMEDIATE_IMAGE|LAST_IMAGE)\n'
        r'\s*ATOMIC_POSITIONS.*?\n(.*?)'
        r'(?=\n\s*(?:INTERMEDIATE_IMAGE|LAST_IMAGE|END_POSITIONS))',
        content, re.DOTALL)
    
    for idx, blk in enumerate(blocks):
        atoms = []
        for line in blk.strip().split('\n'):
            parts = line.split()
            if len(parts) >= 4:
                atoms.append((parts[0], 
                             float(parts[1]), float(parts[2]), float(parts[3])))
        
        collisions = []
        for i, (n1, x1, y1, z1) in enumerate(atoms):
            for j, (n2, x2, y2, z2) in enumerate(atoms):
                if j > i and not (n1 == 'H' and n2 == 'H'):
                    d = math.sqrt((x1-x2)**2 + (y1-y2)**2 + (z1-z2)**2)
                    if d < threshold:
                        collisions.append((d, n1, n2))
        
        collisions.sort()
        status = "CLEAN" if not collisions else f"{len(collisions)} collisions"
        print(f"Image {idx}: {status}")
        for d, n1, n2 in collisions[:3]:
            print(f"  {n1}-{n2}: {d:.4f} Å")

detect_collisions('neb.in')
```

**Threshold**: No non-H-H pair < 0.65 Å. O-H ~0.69 Å (structural water) is acceptable.

---

## B. QE NEB Input Format (SUPERCARD)

### B1. Recommended Format: SUPERCARD Case 1

The SUPERCARD format embeds all image coordinates in a single `neb.in` file. This is the most reliable format for QE 6.8+.

```
BEGIN
BEGIN_PATH_INPUT
  &PATH
    string_method='neb'
    nstep_path=200
    num_of_images=6
    CI_scheme='auto'
    k_max=0.30d0
    k_min=0.15d0
  /
END_PATH_INPUT

BEGIN_ENGINE_INPUT
  &control
    calculation='scf'
    prefix='neb_calc'
    outdir='./tmp/'
    pseudo_dir='/path/to/upf/'
    tprnfor=.true.
    tstress=.true.
  /
  &system
    ibrav=0
    nat=150
    ntyp=6
    ecutwfc=40.0d0
    ecutrho=320.0d0
  /
  &electrons
    conv_thr=1.0d-6
    mixing_beta=0.3d0
    diagonalization='david'
  /
  ATOMIC_SPECIES
  K   39.0983  K.pbe-spn-kjpaw_psl.1.0.0.UPF
  Mg  24.3050  Mg.pbe-n-kjpaw_psl.0.3.0.UPF
  P   30.9738  P.pbe-n-rrkjus_psl.1.0.0.UPF
  O   15.9994  O.pbe-n-kjpaw_psl.0.1.UPF
  H    1.0079  H.pbe-rrkjus_psl.1.0.0.UPF
  Sr  87.6200  Sr.pbesol-spn-kjpaw_psl.1.0.0.UPF
  CELL_PARAMETERS (angstrom)
  11.319  0.0    0.0
  0.0     14.006 0.0
  0.0     0.0    12.390
  K_POINTS (automatic)
  2 2 2 0 0 0

BEGIN_POSITIONS
FIRST_IMAGE
  ATOMIC_POSITIONS (angstrom)
  [IS coordinates]
INTERMEDIATE_IMAGE
  ATOMIC_POSITIONS (angstrom)
  [Image 1 coordinates]
INTERMEDIATE_IMAGE
  ATOMIC_POSITIONS (angstrom)
  [Image 2 coordinates]
LAST_IMAGE
  ATOMIC_POSITIONS (angstrom)
  [FS coordinates]
END_POSITIONS
END_ENGINE_INPUT
END
```

### B2. Critical Format Rules

| Rule | Correct | Wrong |
|------|---------|-------|
| `ntyp` must match ATOMIC_SPECIES count | `ntyp=6` with 6 species | `ntyp=5` with 6 species → error |
| Keywords uppercase | `FIRST_IMAGE`, `LAST_IMAGE` | `first_image` |
| `ibrav=0` requires CELL_PARAMETERS | `CELL_PARAMETERS (angstrom)` present | Missing → "must read cell parameters" |
| `num_of_images` = ATOMIC_POSITIONS blocks | Count matches exactly | Mismatch → undefined behavior |
| `pseudo_dir` no trailing slash | `'/path/to/upf'` | `'/path/to/upf/'` (QE 6.8 bug) |
| Metal systems need smearing | `occupations='smearing'` | Missing → SCF divergence |
| Mixed PBE/PBEsol pseudopotentials | `input_dft='PBE'` to unify | Missing → XC functional conflict |
| Coordinates in Cartesian (angstrom) | `ATOMIC_POSITIONS (angstrom)` | Fractional coordinates |

### B3. Number of Images

- **Simple hopping**: 4-5 images (IS + 2-3 intermediates + FS)
- **Atom exchange**: 6 images recommended (smaller interpolation steps avoid collisions)
- `num_of_images` must be odd for standard NEB; even works with CI-NEB

---

## C. SCNet Cluster Submission

### C1. Cluster Comparison

| Feature | Cluster 1 (cancon) | Cluster 2 (eshell111) | Cluster 3 (qdeshell) |
|---------|--------------------|-----------------------|-----------------------|
| QE versions | 7.0-intel2021 | 6.8-intelmpi-2017 | 6.8-intelmpi-2017 |
| CPU | Intel Xeon 64-core | Hygon C86 64-core | Intel Xeon 64-core |
| Scheduler | SLURM | SLURM | SLURM |
| Partition | kshctest02 | xahdnormal | qdhcnormal |
| DCU required | No | **Yes** (`--gres=dcu:1`) | No |
| Recommended cores | 16-32 | 4 | **32** |
| MPI launcher | `srun` | `mpirun` | `mpirun` |
| MKL setup | module load auto | Manual `LD_LIBRARY_PATH` | module load auto |

### C2. SLURM Submission Template (Cluster 3 — Recommended)

```bash
#!/bin/bash
#SBATCH --job-name=QE_NEB
#SBATCH --partition=qdhcnormal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=32
#SBATCH --time=48:00:00
#SBATCH --output=neb.%j.out
#SBATCH --error=neb.%j.err
#SBATCH --exclude=dcu11

module purge
module load qe/6.8-intelmpi-2017

export OMP_NUM_THREADS=1

cd $SCRATCH_DIR/your_neb_job/
mkdir -p tmp

mpirun -np $SLURM_NTASKS neb.x -inp neb.in > neb.out 2>&1

echo "JOB DONE: $(date)" >> neb.out
```

**Key notes**:
- `--exclude=dcu11`: dcu11 has MPI deadlock issues
- 32 cores recommended for systems >100 atoms (FFT decomposition)
- Use `mpirun`, NOT `srun` (srun has PMI compatibility issues with Intel MPI 2017)

### C3. SLURM Template (Cluster 2)

```bash
#!/bin/bash
#SBATCH --job-name=QE_NEB
#SBATCH --partition=xahdnormal
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=4
#SBATCH --gres=dcu:1
#SBATCH --time=72:00:00
#SBATCH --output=neb.%j.out
#SBATCH --error=neb.%j.err

export QE=/public/software/apps/quantum_espresso/6.8/impi-2017
export MKL=/opt/hpc/software/compiler/intel/intel-compiler-2017.5.239/mkl/lib/intel64_lin
export LD_LIBRARY_PATH=$MKL:$QE/lib:$LD_LIBRARY_PATH
export OMP_NUM_THREADS=1

cd $SCRATCH_DIR/your_neb_job/
mkdir -p tmp

mpirun -n 4 $QE/bin/neb.x -inp neb.in > neb.out 2>&1
```

**Cluster 2 specific**:
- `--gres=dcu:1` is **mandatory** (xahdnormal QOS requirement, even for CPU jobs)
- `LD_LIBRARY_PATH` must include MKL path (not auto-loaded)
- 4 cores max (more causes srun conflicts)

### C4. PBS Template (Cluster 5 — cancon alternative)

```bash
#!/bin/bash
#PBS -N QE_NEB
#PBS -q normal
#PBS -l nodes=1:ppn=32
#PBS -l walltime=48:00:00

module purge
module load qe/7.0-intel2021

cd $PBS_O_WORKDIR
mkdir -p tmp

mpirun -np 32 neb.x -inp neb.in > neb.out 2>&1
```

---

## D. SCF Convergence Troubleshooting

### D1. Common Failure Modes

| Mode | Symptom | Root Cause | Fix |
|------|---------|-----------|-----|
| **A: Davidson oscillation** | `estimated accuracy` bounces 0.05-0.5 Ry | High mixing_beta | `mixing_beta=0.3`, `conv_thr=1.0d-5` |
| **B: Cholesky collapse** | `problems computing cholesky` during SCF | Surface structure + Davidson | Switch to `diagonalization='cg'`, `conv_thr=5.0d-2` |
| **C: cdiaghg(6) at init** | Error before SCF starts | Overlapping atoms in image | Check collision detection; remove problematic image |

### D2. SCF Parameter Recommendations

| Parameter | Bulk systems | Slab/vacuum systems |
|-----------|-------------|-------------------|
| `mixing_beta` | 0.7 | **0.3** (prevents charge sloshing) |
| `conv_thr` | 1.0d-6 | **1.0d-5** (initial), tighten later |
| `diagonalization` | `'david'` | `'cg'` if Cholesky errors |
| `electron_maxstep` | 50 | **80** (CG needs more iterations) |

### D3. When NEB Fails Completely

If all SCF strategies fail on intermediate images but IS/FS converge independently:

1. **Decompose-Relax Strategy**: Run independent `calculation='relax'` on problematic images
2. **Rigid Lattice Scan**: Fix cell, scan reaction coordinate with independent SCF points
3. **Switch code**: QE 7.0 (Cluster 1) has better CG convergence than QE 6.8

---

## E. Cross-Cluster Migration

### E1.打包与传输

```bash
# On source cluster
cd $SCRATCH_DIR/
tar czf ~/neb_migration.tar.gz neb_job/ upf/

# Download to local (via SCP)
scp -P <port> <user>@<source>:~/neb_migration.tar.gz /tmp/

# Upload to destination cluster
scp /tmp/neb_migration.tar.gz <user>@<dest>:~/

# On destination cluster
tar xzf ~/neb_migration.tar.gz -C $SCRATCH_DIR/
```

### E2. Post-Migration Checklist

- [ ] Update `pseudo_dir` path in `neb.in`
- [ ] Update `outdir` path in `neb.in`
- [ ] Verify pseudopotentials exist at new path
- [ ] Rewrite SLURM script for new cluster (partition, modules, MPI launcher)
- [ ] Clean old output: `rm -f neb.*.out neb.*.err tmp/`
- [ ] Test with `neb.x -inp neb.in` (single step) before full submission

---

## F. Output Files

After successful NEB:

| File | Content |
|------|---------|
| `neb.dat` | Energy vs image index |
| `neb.axsf` | Atomic positions (AXSF format, open with VESTA) |
| `neb.xyz` | XYZ trajectory |
| `neb.path` | Path information |
| `neb.out` | Full output (search "JOB DONE" for success) |

### Post-Processing

```python
import numpy as np
import matplotlib.pyplot as plt

# Read energy profile
data = np.loadtxt('neb.dat')
images = data[:, 0]
energies = data[:, 1] - data[:, 1].min()  # Relative to IS

plt.figure(figsize=(6, 4))
plt.plot(images, energies, 'o-', color='#0072B2', linewidth=2, markersize=8)
plt.xlabel('Image Index', fontsize=12)
plt.ylabel('Energy (eV)', fontsize=12)
plt.title('NEB Energy Profile', fontsize=14)
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('neb_barrier.png', dpi=300)
plt.savefig('neb_barrier.csv', fmt='%.6f')  # For Origin import

# Find barrier
barrier_idx = np.argmax(energies)
print(f"Forward barrier: {energies[barrier_idx]:.3f} eV at image {barrier_idx}")
print(f"Reverse barrier: {energies[-1] - energies[barrier_idx]:.3f} eV")
```

---

## G. Common Errors & Solutions

| Error | Cause | Solution |
|-------|-------|----------|
| `species Sr nonexistent` | `ntyp` < actual species count | Match `ntyp` to ATOMIC_SPECIES rows |
| `libmkl_intel_lp64.so: cannot open` | MKL not in LD_LIBRARY_PATH | Add MKL path to LD_LIBRARY_PATH |
| `Neither a file to parse` | QE 6.8 neb.x format incompatibility | Use SUPERCARD format (Case 1) |
| `reading namelist path` | `&PATH` format incompatible | Use `&PATH` inside BEGIN_PATH_INPUT |
| `QOSMinGRES` | Missing DCU in xahdnormal | Add `--gres=dcu:1` |
| `Atoms overlap` | Atom index mismatch between IS/FS | Fix atom sorting (nearest-neighbor matching) |
| `negative rho` (charge oscillation) | mixing_beta too high | Reduce to 0.3 |
| SCF stalls at `initial path length` | Node issue or insufficient MPI cores | Exclude problematic node; use 32 cores |
| `conflicting values for igcx` | `dft='PBE'` conflicts with pseudo | Remove `dft` parameter from input |

---

## H. Pre-Submission Checklist

- [ ] `ntyp` == number of ATOMIC_SPECIES rows
- [ ] `nat` == atom count in IS and FS
- [ ] `num_of_images` == count of ATOMIC_POSITIONS blocks in neb.in
- [ ] `pseudo_dir` points to existing directory (no trailing slash)
- [ ] All pseudopotential files exist and are not corrupted
- [ ] IS and FS atom ordering is consistent (same index = same physical atom)
- [ ] Collision detection shows all images CLEAN
- [ ] `outdir` directory exists (`mkdir -p tmp`)
- [ ] Metal systems: `occupations='smearing'` added
- [ ] Mixed PBE/PBEsol: `input_dft='PBE'` added
- [ ] SLURM script uses `mpirun` (not `srun` for Intel MPI 2017)
- [ ] No stale `pw_*.in` files in working directory (when using SUPERCARD)
- [ ] Tested `neb.x -inp neb.in` for 1 step before full submission

---

## License

Apache License 2.0
