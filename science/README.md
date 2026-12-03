# Scientific reading route

The receiver turns an unknown pulse into a subset label using one simultaneous interrogation. Follow the argument from the effects that can legally report a label to the circuit that implements them.

| Question | Account |
| --- | --- |
| What is the sensing interface and why does an exact report isolate the highest-degree moment? | [Model and moment isolation](model.md) |
| What is the smallest reference that can ever report a location, and what happens for a single affected site? | [Exact endpoints](exact-endpoints.md) |
| How does the optimum depend on a larger finite budget? | [Finite frontier and scaling](exact-frontier.md) |
| How many idle qubits suffice to match the local Bell receiver exactly? | [Unit-gain reference width](unit-gain-width.md) |
| Which operations realize the receiver, and what do they cost? | [Number-conserving implementation](implementation.md) |

The [prior-work comparison](../references/RELATED_WORK.md) identifies the independent Bell receiver that supplies a matched pointwise benchmark. The [finite checks](../verification/README.md) exercise the algebra and small receivers.

The operative resource is the number of idle two-level charge modes present during the pulse. Fixing the total excitation alone still permits relational coherence between different sensor charges. With $`r`$ idle qubits it spans at most $`r+1`$ adjacent charges. The degree of the conclusive signal then controls the minimum spread, while the preparation and readout determine how efficiently the spread is used. The modular receiver shows that exact minimum-width optimality can be obtained without a single array-wide entangling readout when configurable routing is available.

The width at onset and the width at unit gain answer different resource questions. At onset, the compensated charge sector first supports all required moments. At unit gain, the sensor charge distribution must reproduce the binomial moments through degree $`2k`$ within its allowed band.
