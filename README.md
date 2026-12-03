# Quantum Trajectory Reference Threshold

**How many idle qubits does a sensor array need to identify an unknown disturbance with zero wrong locations?** One pulse rotates an unknown set of $`k`$ of $`N`$ sensors about a known axis, by an unknown angle $`\theta`$. A fixed number-conserving receiver reports the affected set or abstains. The idle qubits are the only bypass systems that can store compensating excitation during the pulse.

The best worst-label success at angle $`\theta`$ is $`\eta^*_{N,k}(r)\sin^{2k}(\theta/2)`$, where $`r`$ counts idle reference qubits. For $`1\leq k\leq\lfloor N/2\rfloor`$ the coefficient obeys

| Reference budget | Optimal normalized success |
| --- | --- |
| $`r\lt k`$ | $`0`$ |
| $`r=k`$ | $`1/\binom Nk`$ |
| Single affected site, any $`r`$ | $`\min\{1,r^2/N\}`$ |
| Fixed $`k`$, arbitrary $`r\geq k`$ | $`\Theta_k\!\left(\min\{1,(r^2/N)^k\}\right)`$ |

A local Bell receiver uses one idle partner per sensor. The single-site receiver matches its success with $`\lceil\sqrt N\rceil`$ idle qubits. At the minimum budget $`r=k`$, randomly partitioning the sensors into $`k`$ groups and running a one-idle-qubit receiver on each achieves the exact optimum. This construction uses a linear number of ideal pair rotations and neutral controls given configurable routing. Both comparisons count bypass qubits separately from control and routing cost.

At full normalized gain, the least reference width has a sharp constant. At fixed $`k`$ it is asymptotic to $`z_k\sqrt N`$, where $`z_k`$ is the largest root of the probabilists' Hermite polynomial of degree $`k+1`$. For example, two affected sites need asymptotically $`\sqrt{3N}`$ idle qubits. The [exact two-site rule](science/unit-gain-width.md#exact-width-for-two-affected-sites) accounts for the parity of the allowed charges. If $`k\to\infty`$ with $`k=o(\sqrt N)`$, the least width is asymptotic to $`2\sqrt{kN}`$. The [construction](science/unit-gain-width.md#an-explicit-sparse-charge-law-for-fixed-trajectory-size) uses a probability law on a narrow band of integer sensor charges and returns to the same number-conserving receiver.

## Read the science

- [Model](science/model.md) defines the one-round promise and proves why a conclusive label isolates the degree-$`k`$ signal.
- [Exact endpoints](science/exact-endpoints.md) derives the minimum width, the reciprocal detector and the exact single-site curve.
- [Finite frontier](science/exact-frontier.md) constructs the finite-budget optimum through a moment Gram matrix and proves the fixed-$`k`$ scaling.
- [Unit-gain reference width](science/unit-gain-width.md) proves the sharp width laws and constructs charge distributions that match the unrestricted benchmark.
- [Implementation](science/implementation.md) describes the number-conserving circuits and their cost assumptions.
- [Related work](references/RELATED_WORK.md) traces the known-angle trajectory model, the uncalibrated Bell benchmark and the reference-frame setting.

The [learning route](learning/README.md) starts from a two-sensor calculation and develops the results in [30 milestones](learning/MILESTONES.md). The [verification guide](verification/README.md) gives the commands for the receiver and integer-band checks.

## Purpose and contact

This repository records the science and supports self-directed learning. For discussion or potential collaboration, contact Ruge Lin at [gogoko699`gmail.com](mailto:gogoko699`gmail.com).
