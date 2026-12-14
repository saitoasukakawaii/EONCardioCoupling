# MONO-15c: collective native-domain checkpoint generations

TeamCoupler now provides collective save_checkpoint(path) and
load_checkpoint(path) on the original world/team partition. No global
pressure vector or centralized native model state is gathered. Each rank
writes a versioned, checksummed descriptor with world/team identity,
junction map, local pressures, clock and native model checkpoint payload.
The replicated model descriptor must agree within a team. A new shared
directory is required; rank files are closed and renamed from partial
files, and COMPLETE is published by world rank zero only after all rank
files are visible. Existing and incomplete generations are refused.

Load validates every envelope, clock, team membership, port mapping and
global shared pressure before any native restore collective. Clone the
accepted model on every rank, restore into candidates and validate the
backend clock; swap all accepted states only after the world-wide
success vote. Failed restores do not change the physical state, pressure
or clock. Scratch residual vectors can be overwritten. Native model
restore must honor its existing collective contract.

This is same-partition restart, not repartition or arbitrary MPI fault
recovery. A shared filesystem is required. FSI HDF5 generations remain
in the original native checkpoint root, and must not be garbage
collected while a team descriptor references them. COMPLETE provides
logical publication ordering, not fsync/power-loss durability; the FNV
checksum is for accidental corruption, not authentication. No overwrite
or deletion of user checkpoint directories is performed.

Synthetic 2/4-rank tests exercise fresh-model restore, exact continuation,
no-overwrite, a corrupted single rank and missing COMPLETE rollback.
The native 0D/1D/two-rank FSI fixture saves after two accepted windows,
restores fresh native models on the same communicators/partition, and
compares two resumed windows against uninterrupted computation.
Independent audit checks raw restart discrepancies. CI pending.
