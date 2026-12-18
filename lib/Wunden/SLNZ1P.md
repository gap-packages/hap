# Projective resolutions for SL(n, Z[1/p])

Use `SLnZ1pProjectiveResolution(n,p)` to construct a projective resolution
and compute homology for the group of determinant-one matrices over Z[1/p].
Here n is an integer at least 2 and p is prime. Start with n = 3 and p = 2.
Larger examples can take considerably more time and memory.

## 1. Install the optional program on Linux

Run the following commands in a terminal. On Debian or Ubuntu, install the
build dependencies if needed.

```bash
sudo apt install git build-essential cmake libeigen3-dev libgmp-dev libboost-serialization-dev
```

Other distributions need Git, Make, CMake 3.18 or newer, a C compiler,
a C++20 compiler and development files for Eigen3, GMP and Boost Serialization.

Change to the Wunden directory. For example, if HAP is
installed in ~/.gap/pkg/hap, run

```bash
cd "$HOME/.gap/pkg/hap/lib/Wunden"
bash install-dual-perfect.sh
# Optional. Run the next line only if the installer asks you to update PATH.
export PATH="$HOME/.local/bin:$PATH"
gap
```

Run the script as your usual user. It downloads [dual-perfect v0.1.0](https://github.com/fred1728/dual-perfect/releases/tag/v0.1.0)
and a compatible nauty fork from GitHub at pinned commits, compiles both,
and runs a rank 3 test. On success it installs or replaces
`~/.local/bin/PERF_DualPerfectComputation`. Temporary build files are removed.
Other HAP features do not require this program.

For a custom location use `bash install-dual-perfect.sh --prefix "$HOME/tools"`
and put `$HOME/tools/bin` first on PATH instead. To keep the setting for future
Bash sessions, add the corresponding export command to ~/.bashrc.
Start GAP from a shell with the updated PATH.

## 2. Check the installation

In a fresh GAP session run

```gap
LoadPackage("hap");
PathSystemProgram("PERF_DualPerfectComputation");
C := SLnZ1pCycleLift(3);;
List(C.complex().cells, Length);
C.close();
```

Expect the installed path and cell counts `[ 1, 1, 2, 1 ]`.
HAP loads the GAP functions automatically. Skip any standalone Read command.
If the path is `fail` or points to an older copy, check
`command -v PERF_DualPerfectComputation` in the terminal, correct PATH,
and restart GAP. If compilation fails, check the first compiler or CMake
error and the prerequisites above. The installer uses a specific nauty
fork because the program needs its extended Traces interface.

## 3. Construct a resolution and compute homology

Continue in GAP with

```gap
P := SLnZ1pProjectiveResolution(3,2);;
Length(P);
GroupOfResolution(P);
Homology(P,1);
```

For this example the first homology is trivial, displayed as `[ ]`.
The group is SL(3, Z[1/2]). The coefficient ring is Z[1/6].
In general the coefficient ring inverts all primes at most n+1, so
torsion at those primes is omitted. A zero result over this ring alone
does not determine integral homology.

Use `Homology(P,d)` for a nonnegative degree d.
`SL3Z1pProjectiveResolution(p)` is shorthand for the rank 3 constructor.
For a more thorough check run

```gap
P!.validate();
```

This checks that the boundary squares to zero and respects stabilizer
actions. It should return `true` and may take longer than the initial example.
