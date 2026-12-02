# Adaptive response-space selection for sample-based quantum diagonalization

## Project overview

This project tests an adaptive classical rule for choosing determinants in the response space used to calculate particle-addition spectra after sample-based quantum diagonalization (SQD). The current prototype compares a simple source-amplitude ranking with a frequency-dependent response-residual ranking at a fixed determinant budget.

The first benchmark is a small spinful Anderson impurity model. Exact diagonalization supplies a reference ground state and spectrum, allowing the selection error to be measured independently of quantum hardware, sampling noise, and ground-state approximation error.

The primary question is:

> For the same response-space dimension, does selecting configurations by the unresolved response residual produce a more accurate spectrum than selecting them by their direct source amplitude?

A second question is whether any improvement compensates for the computational cost of repeatedly evaluating the residual.

## Relation to SQD

SQD uses quantum measurement outcomes to propose computational-basis configurations, forms a subspace from those configurations, and diagonalizes the Hamiltonian classically within the subspace. Ground-state SQD constructs a useful approximation to a low-energy state. Spectral calculations also require response spaces in neighboring particle-number sectors.

The proposed selector acts after a source state and a candidate pool have been obtained. It decides which candidate determinants to include in a response-space solve. It does not replace quantum measurement, SQD ground-state preparation, or the final classical linear solve.

This distinction gives three separate possible sources of error:

1. Ground-state error in the energy and state supplied to the spectral calculation.
2. Candidate-discovery error when important determinants are absent from the candidate pool.
3. Response-space selection error when useful candidates are available but omitted from the selected subset.

The current script isolates item 3 by using an exact ground state and a complete small response sector.

## Model Hamiltonian

The benchmark uses one interacting impurity orbital coupled to three bath orbitals. Each spatial orbital has spin-up and spin-down modes. The Hamiltonian is

\[
H=\sum_{p=0}^{n_{\rm orb}-1}\sum_{\sigma\in\{\uparrow,\downarrow\}}
\epsilon_p c^\dagger_{p\sigma}c_{p\sigma}
+U n_{0\uparrow}n_{0\downarrow}
+\sum_{p=1}^{n_{\rm orb}-1}\sum_\sigma V_p
\left(c^\dagger_{0\sigma}c_{p\sigma}+c^\dagger_{p\sigma}c_{0\sigma}\right).
\]

Orbital 0 is the impurity. The code sets \(\epsilon_0=0\), bath energies \((-0.65,0.25,0.8)\), equal impurity-bath hoppings \(V_p=0.35\), and interaction \(U=4\) by default. These parameters can be varied through the command line for \(U\).

There are four spatial orbitals and eight spin orbitals. The calculation uses fixed particle number \(N=4\) for the ground state. Its determinant dimension is

\[
D_N={8\choose4}=70.
\]

Particle addition is performed in the \(N+1=5\) sector, whose dimension is

\[
D_{N+1}={8\choose5}=56.
\]

These small spaces allow exact diagonalization for validation.

## Determinants and fermionic signs

Each determinant is stored as a bit string \(x\). Bit \(q\) is one when spin orbital \(q\) is occupied. Under the fixed mode ordering, creation and annihilation act as

\[
c_q^\dagger|x\rangle=(-1)^{\sum_{j<q}n_j(x)}|x\cup\{q\}\rangle,
\]

\[
c_q|x\rangle=(-1)^{\sum_{j<q}n_j(x)}|x\setminus\{q\}\rangle,
\]

when the operation is allowed, and produce zero otherwise. The parity factor accounts for anticommutation of fermionic operators. The Hamiltonian matrix is built by applying the diagonal occupation terms and hopping operators to each determinant. The assembled matrix is symmetrized numerically as \((H+H^\dagger)/2\).

## Ground state and particle-addition source

Exact diagonalization in the \(N\)-particle sector gives

\[
H_N|\psi_0\rangle=E_0|\psi_0\rangle.
\]

The particle-addition source in the \(N+1\) sector is

\[
|b\rangle=c^\dagger_{0\uparrow}|\psi_0\rangle.
\]

The current script adds one impurity spin-up electron. Other orbitals and spin channels can be included in future experiments.

## Green function as a linear solve

For real frequency \(\omega\) and broadening \(\eta>0\), define

\[
z(\omega)=E_0+\omega+i\eta.
\]

The particle-addition Green function, in the convention used in the code, is

\[
G^+(\omega)=\langle b|[z(\omega)I-H_{N+1}]^{-1}|b\rangle.
\]

Instead of forming the inverse explicitly, solve

\[
[z(\omega)I-H_{N+1}]|u(\omega)\rangle=|b\rangle,
\qquad G^+(\omega)=\langle b|u(\omega)\rangle.
\]

The usual spectral intensity is

\[
A^+(\omega)=-\frac{1}{\pi}\operatorname{Im}G^+(\omega),
\]

for this resolvent convention. The prototype compares the complex Green function at each grid point, which is a stricter and more information-rich comparison than comparing only its imaginary part. A later study should report both Green-function error and spectral-intensity error.

## Projected response problem

Let \(S\) be a selected set of response determinants and \(P_S\) its projector. The Galerkin response \(|u_S\rangle\), constrained to the span of \(S\), solves

\[
P_S[zI-H_{N+1}]P_S|u_S\rangle=P_S|b\rangle.
\]

In coordinates this is

\[
[zI-H_{SS}]u_S=b_S,
\]

where \(H_{SS}=P_SH_{N+1}P_S\) and \(b_S=P_Sb\). The corresponding estimate is

\[
G^+_S(\omega)=b_S^\dagger u_S(\omega).
\]

The determinant budget is \(|S|=m\). Both selectors are compared at the same \(m\), so the central comparison is accuracy at equal response-space dimension.

## Selector A: direct source amplitude

The baseline score for determinant \(x\) is

\[
s_x^{\rm source}=|b_x|^2.
\]

The selector keeps the configurations with the largest values. This prioritizes determinants with the largest direct overlap with the particle-addition source. It ignores how the Hamiltonian couples the source to other configurations, and it does not depend on the target frequency interval.

## Selector B: adaptive response residual

For a current selected space \(S\), solve the projected response problem and extend \(u_S\) by zeros outside \(S\). Its full-space residual is

\[
r_S(\omega)=b-[z(\omega)I-H_{N+1}]u_S(\omega).
\]

The Galerkin equations make this residual zero on selected rows, up to numerical precision. On omitted rows, it indicates how much of the full equation remains unsatisfied. The score for an unselected determinant \(x\) is

\[
s_x^{\rm residual}=\sum_{\omega_k\in\Omega}|[r_S(\omega_k)]_x|^2,
\]

where \(\Omega\) is the sampled frequency grid. The algorithm adds the candidate with the largest score, recomputes the projected solves, and repeats until the determinant cap is reached.

For nonuniform grids or selected frequency windows, use quadrature or application weights:

\[
s_x=\sum_k w_k|r_{S,x}(\omega_k)|^2.
\]

The weights must be stated and normalized. Without weights, densely sampled frequency regions receive more influence simply because they contain more grid points. The current code uses an unweighted sum on a uniform grid.

The residual score is a ranking heuristic. A large residual coordinate does not guarantee a particular amount of spectral-error reduction when the determinant is added. A key validation is to compare each score with the actual change in error after that addition.

## Residual error relation and bound

Write \(A=zI-H_{N+1}\). The exact response satisfies \(Au=b\), while an approximate response \(u_S\) has residual \(r=b-Au_S\). Therefore

\[
u-u_S=A^{-1}r.
\]

Since \(H_{N+1}\) is Hermitian and \(\operatorname{Im}z=\eta\), the resolvent norm obeys

\[
\|A^{-1}\|_2\leq\frac{1}{\eta}.
\]

It follows that

\[
\|u-u_S\|_2\leq\frac{\|r\|_2}{\eta},
\]

and for the Green function,

\[
|G^+(\omega)-b^\dagger u_S|
=|b^\dagger A^{-1}r|
\leq\frac{\|b\|_2\|r\|_2}{\eta}.
\]

This is an a posteriori bound for a known Hamiltonian and source vector. It can become loose when \(\eta\) is small. It does not account for error in \(E_0\), \(|\psi_0\rangle\), or \(|b\rangle\). The code uses the residual coordinates to rank candidates. It does not currently print the rigorous bound.

## Evaluation metrics

At frequencies \(\omega_k\), the current script calculates mean absolute complex Green-function error

\[
\epsilon_{\rm MAE}=\frac{1}{N_\omega}\sum_{k=1}^{N_\omega}
|G^+_S(\omega_k)-G^+(\omega_k)|,
\]

and relative mean error

\[
\epsilon_{\rm rel}=\frac{\epsilon_{\rm MAE}}
{N_\omega^{-1}\sum_k|G^+(\omega_k)|+10^{-15}}.
\]

The CSV also records response-solve time, selected determinant count, exact response-sector dimension, candidate-pool size, and ground energy. Small matrix runtimes are only code diagnostics and should not be interpreted as evidence of scaling advantage.

A complete study should also report spectral-intensity error, integrated spectral weight, peak locations and widths, target-window error, and residual norms. If finite-shot or randomized sampling is added, report means and uncertainty across independent seeds.

## Algorithm outline

1. Construct the \(N=4\) Hamiltonian and diagonalize it exactly.
2. Construct the \(N+1\) Hamiltonian and the particle-addition source vector.
3. Evaluate the exact Green function on the chosen frequency grid.
4. Rank determinants by source amplitude and retain the top \(m\).
5. Starting from an empty set, repeatedly solve the current projected response problem, evaluate the full residual at each frequency, and add the candidate with the largest accumulated residual score.
6. Evaluate both reduced Green functions and compare them with the exact reference.
7. Print metrics and write the results to a CSV file.

## Running the experiment

Install dependencies:

```bash
python -m pip install numpy scipy
```

Run defaults:

```bash
python sqd_spectral_selection.py
```

Set parameters and choose a CSV filename:

```bash
python sqd_spectral_selection.py --U 4.0 --cap 10 --eta 0.15 --wmin -3 --wmax 3 --nfreq 101 --csv results.csv
```

The CSV is saved in the current directory. Repeat across determinant caps and physical parameters to obtain convergence curves.

## What the current benchmark can and cannot establish

The benchmark can establish whether the response-residual rule improves on direct-source ranking for this small model, frequency grid, and determinant budget. It provides exact references and makes the response-space selection effect visible.

It cannot establish quantum advantage, performance on realistic molecular systems, robustness to sampling noise, or scalability. The full Hamiltonian and exact ground state are available classically. The candidate pool is the full 56-determinant response sector because the current implementation has access to every determinant. In a realistic SQD workflow, one must specify which candidates are actually proposed by measurements or generated by a defined expansion rule. Full residual evaluation may also be too expensive at larger dimensions.

## Research plan

### Stage 1: Small-system validation

Sweep the determinant cap, interaction strength, broadening, and frequency window. Compare errors against the exact spectrum. Repeat for multiple bath energies and hopping values. Plot spectral accuracy against determinant count and total runtime.

### Stage 2: Diagnose where the gains come from

Measure whether residual-selected determinants are primarily direct-source configurations, Hamiltonian-connected configurations, or configurations that matter only through longer-range coupling. Compare the residual score to the realized error reduction after each selected determinant. This tests whether the score predicts useful additions.

### Stage 3: Add approximate ground states

Replace exact \(E_0\) and \(|\psi_0\rangle\) with a selected-subspace estimate. Track ground-state energy error, source-vector error, and response-space truncation error separately. This establishes whether response selection remains useful when the input state is imperfect.

### Stage 4: Restrict the candidate pool

Simulate or collect a measurement-derived candidate pool. Apply both selection rules only to available candidates. Compare with the full-pool result to quantify candidate-discovery error separately from response-selection error.

### Stage 5: Add sampling noise and qDRIFT

Introduce finite-shot counts and randomized time-evolution circuits if studying SQD or sample-based Krylov preparation. Keep total shots or circuit executions fixed while varying circuit count and shots per circuit. This separates the effect of quantum candidate discovery from the classical response-space selector.

### Stage 6: Evaluate Google-inspired spectral estimates

Consider a sparse-random-Hamiltonian or free-probability approximation only after measuring the cost of residual construction. The needed quantity is candidate-dependent response information weighted by coupling to the source. Compare any estimator against direct sparse-matrix residuals and short Lanczos calculations. Guarantees for specific sparse random ensembles do not automatically apply to impurity or molecular Hamiltonians, so transfer must be demonstrated.

## Success criteria

A compelling result would show that, across several instances, the adaptive selector lowers a physically relevant spectral error at fixed determinant budget, or reaches a target error with fewer determinants. It must include the complete selection cost, including candidate generation and residual or spectral-estimator calculations. For an SQD claim, the effect should persist when the ground-state estimate and candidate pool come from an SQD-like measurement workflow.

The provided script is the first controlled test of this hypothesis. Its purpose is to determine whether adaptive response-space selection merits a more realistic SQD implementation.
