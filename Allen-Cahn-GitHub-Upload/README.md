# The Allen–Cahn equation in MATLAB

**Durham University · Computational Mathematics II · Group Aardvarks**

We compare forward Euler and semi-implicit Euler for the one-dimensional Allen–Cahn equation on $[-2,4]$ with $\varepsilon=0.01$. We use an exact travelling wave to measure numerical error and track the discrete energy to see when each method loses stability.

## Reproduce the results

In MATLAB, open the folder containing this README. Run the following commands in the Command Window.

```matlab
cd matlab
run_all
```

The code uses MATLAB R2026b and needs no input data. A successful run ends with `All checks passed.` It creates four PDF figures in `images/` and ten CSV files in `results/`. Running it again replaces those files.

## Find the code for each section

| Section | MATLAB source | Report output |
| --- | --- | --- |
| 1. Finite-difference schemes | [Forward Euler](matlab/forward_euler.m) and [semi-implicit Euler](matlab/semi_implicit_euler.m) | Figure 1 compares the profiles and the maximum difference between the schemes. |
| 2. Travelling-wave solution | `checkWave` in [run_all.m](matlab/run_all.m) | The Command Window reports the wave speed and confirms the checks on the exact solution. |
| 3. Wave-front position and error | [allen_cahn_part3.m](matlab/allen_cahn_part3.m) | Figure 2 and Table 1 show how the error changes with grid spacing and time step. |
| 4. Energy dissipation and stability | [allen_cahn_part4.m](matlab/allen_cahn_part4.m) | Figure 3 and Table 2 show when the discrete energy increases. |
| 5. Spatially uniform solution | [allen_cahn_part5.m](matlab/allen_cahn_part5.m) | Figure 4 and Table 3 compare time steps after doubling the reaction rate. |

## Check two results

At $T=10$, the exact wave front is at $x\approx0.21213$. In `results/task3_base.csv`, both schemes put it near $0.276$. In the last row of `results/task3_mesh.csv`, the positions in the `xFE` and `xSI` columns are both close to $0.2122$.

In `results/task4_time.csv`, the row for $\tau=2$ shows one energy increase for forward Euler and none for semi-implicit Euler. At $\tau=2.5$, both methods break down. Table 2 includes that run, but Figure 3 omits it so the other curves remain readable.
