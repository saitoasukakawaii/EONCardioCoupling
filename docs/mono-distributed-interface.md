# MONO-15a / MONO-17a — distributed reduced interface

PETSc-enabled builds expose solve_distributed_reduced_petsc(comm,...).
Each domain has exactly one owner rank, with local frozen A/solve_A/B/C/D
actions. The caller owns domain allocation and MPI/PETSc lifetime.
Pressure rows use PETSc contiguous distributed ownership independently
of domain ownership. Local unique port IDs define a VecScatter from the
distributed vector. Each domain action gathers only those pressure
slots, performs its local solve and scatters signed contributions by
additive assembly. Repeated junction IDs and ranks with no domains are
supported. Global degree and scalar configuration are collectively
checked. Callback failures synchronize before the next collective;
no C++ exception unwinds through a PETSc C callback.

GMRES/FGMRES use the fixed exact MatShell. Optional caller-supplied
approximate diagonal contributions are summed on owned rows for a
Jacobi PC. No global exact Schur matrix or allgathered pressure vector.
True reduced and reconstructed full junction residuals use global norms;
internal corrections and native residuals are returned only to the
owner rank. The existing replicated API and Coupler remain unchanged.
Domain callbacks in this initial interface must NOT communicate on the
outer communicator; native distributed FSI team ownership and a
distributed block Schur PC are separate remaining tasks.

Tests on one/two ranks compare known independent ring solutions at
32, 2048 and 8192 junctions; an 8-junction concentrated-domain case
exercises empty-domain ranks. Reject rank-local callback failure and
rank-disagreeing options. CI exports max local pressure slots, total
slots, iteration count, residuals, correction errors and max wall time,
with independent audit and hashes. Slot counts and correctness are
acceptance conditions; CI wall times are observational, not a
hardware-controlled scaling/speedup claim. Qualification pending.
