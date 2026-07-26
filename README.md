# SCNet QE NEB Workflow

Quantum ESPRESSO Nudged Elastic Band (NEB) workflow guide for SCNet HPC clusters.

## What's Included

- **Endpoint validation** — cell consistency, atom count, migration distance checks
- **Input generation** — SUPERCARD format with collision detection
- **Multi-cluster submission** — SLURM templates for Clusters 1-3
- **SCF convergence** — troubleshooting Davidson oscillation, Cholesky collapse, cdiaghg errors
- **Cross-cluster migration** — transferring jobs between SCNet clusters
- **Post-processing** — energy profile plotting and barrier extraction

## Quick Start

1. Validate IS/FS endpoints (Section A2)
2. Generate `neb.in` using SUPERCARD format (Section B)
3. Run collision detection (Section A4)
4. Submit using cluster-specific SLURM template (Section C)
5. Monitor and troubleshoot SCF convergence (Section D)

## Tested On

| Cluster | QE Version | Status |
|---------|-----------|--------|
| Cluster 1 (cancon) | QE 7.0-intel2021 | ✅ |
| Cluster 2 (eshell111) | QE 6.8-intelmpi-2017 | ✅ |
| Cluster 3 (qdeshell) | QE 6.8-intelmpi-2017 | ✅ |

## License

Apache License 2.0
