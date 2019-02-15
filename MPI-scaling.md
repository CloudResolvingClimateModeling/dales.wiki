# MPI scaling tests

## Optimization ideas

### Allreduce

* there are several ALLREDUCE in `tstep`, used to determine the maximal permitted time step. Try merging these into one call exchanging all variables.

### Halo exchange
* halo exchange with excj is synchronous. Try making asynchronous and do some other work while exchange is done.
* [PALM]() uses isend / irecv for 4 neighbors, then wait.
* instead of copying data to/from buffers, define an mpi data type.
* consider MPI_Neighbor_alltoall (MPI 3)
[MPI code examples, slides](www.mcs.anl.gov/~thakur/sc13-mpi-tutorial)

* somewhere in thermo code, diagnostic variables (ekh, ekm ?) are exchanged. Could the halo be calculated locally instead?
* already done: eliminate excj of all m-fields, which were not needed.

### Poisson solver
* `fillps()` does three `excj()` of `pup`, `pvp`, `pwp`. The `pwp` exchange is not needed at all. 'pup' needs to be exchhanged only in i, pvp only in j - see the following code where these fields are used.

Note: all-to-all in the Fourier transform: each process sends *different* pieces of data to each of the other processes. [PALM](https://palm.muk.uni-hannover.de/trac/browser/palm/trunk/SOURCE/poisfft_mod.f90) also uses this
for the FFT transposes. 

### Current fourier logic:
* shuffle the data so that full rows (along i) are together (among nprocx processes in a row)
* fourier transform rows
* shuffle back
* shuffle the data so that full columns (along j) are together (among nprocy processes in a column)
* fourier transform columns
* shuffle back

* solve equation system

* reverse Fourier transform (as above)

8 all-to-all needed, within rows or columns of processors.
Can avoid the innermost two shuffles, if the solve step is rewritten to work on shuffled data.


### Alternative (nproc < kmax):
* shuffle data so that horizontal slices are together
* transform rows
* transform columns
* the solve equations in place (note no shuffle, may require exchange with neighbors)
* reverse transform columns
* reverse transform rows
* shuffle data back


### Try an MPI FFT library. 
[FFTW](http://fftw.org/doc/Distributed_002dmemory-FFTW-with-MPI.html) - seems FFTW splits data only in slabs when doing 2D FFT.


## Weak scaling tests on Lisa

### Scaling tests performed with recommended type on nodes (cpu3)
[[images/Dales_cpu3.jpg | width = 400px]]

### Scaling tests performed with infiniband
[[images/Dales4.2Scaling.jpg | width = 400px]]

