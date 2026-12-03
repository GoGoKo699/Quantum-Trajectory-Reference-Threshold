# Least bypass width at unit gain

Let $`r_*(N,k)`$ be the minimum number of idle reference qubits needed to attain the local Bell receiver's success coefficient one in the [existing model](model.md). This means success probability $`\sin^{2k}(\theta/2)`$ on every label and pulse angle, with abstention allowed. These results count idle qubits during the one simultaneous pulse.

Let $`X=(2W-N)/\sqrt N`$ for $`W\sim\mathrm{Bin}(N,1/2)`$. Define $`J_{N,k}`$ to be the symmetric tridiagonal matrix on the coordinates $`0,\ldots,k`$ with zero diagonal and positive off-diagonals

```math
a_j=\sqrt{j(1-(j-1)/N)},\qquad j=1,\ldots,k.
```

Write $`z_{N,k}`$ for its largest eigenvalue, and let $`z_k`$ be the largest root of the probabilists' Hermite polynomial $`\mathrm{He}_{k+1}`$.

| Regime | Unit-gain width |
| --- | --- |
| Fixed $`k`$, $`N\to\infty`$ | $`r_*(N,k)/\sqrt N\to z_k`$ |
| $`k\to\infty`$ with $`k=o(\sqrt N)`$ | $`r_*(N,k)\sim 2\sqrt{kN}`$ |
| $`k=2`$, every $`N\ge4`$ | [Exact rule by parity](#exact-width-for-two-affected-sites) |

For every $`N\ge2k`$, the nonasymptotic lower bound is $`r_*(N,k)\ge\sqrt N z_{N,k}`$. For fixed $`k`$ and all sufficiently large $`N`$, an explicit distribution on at most $`2k+2`$ charge levels attains unit gain with $`r\le\sqrt N z_{N,k}+3`$. The construction using a [finite moment program](#an-integer-band-for-growing-trajectory-size) also has a separate nonasymptotic bound and is uniform in the growing-$`k`$ regime.

## Unit gain forces the binomial moments

Use the [moment Gram criterion](exact-frontier.md#a-finite-semidefinite-program-and-its-receiver). For one sector, an exchangeable law of sensor charge $`W`$ gives

```math
G_{A,B}=\mathbb E[Z_{A\triangle B}],\qquad |A|,|B|\le k.
```

The effect completing a common coefficient $`\eta`$ exists precisely when $`G-\eta P\succeq0`$, where $`P`$ projects on the coordinates of size $`k`$. At $`\eta=1`$, each size-$`k`$ diagonal of $`G-P`$ is zero. The positivity inequality $`|M_{i,j}|^2\le M_{i,i}M_{j,j}`$ forces every off-diagonal from those rows to vanish. Every nonempty $`D`$ with $`|D|\le2k`$ appears as $`A\triangle B`$ for some $`|A|=k`$ and $`|B|\le k`$. Indeed, take $`|A\cap D|=\lceil |D|/2\rceil`$ and fill $`A`$ outside $`D`$, possible since $`N\ge2k`$. Then $`B=A\triangle D`$ has size at most $`k`$.

Consequently every parity moment through degree $`2k`$ vanishes. For an exchangeable distribution its degree-$`j`$ parity is the normalized Krawtchouk polynomial of the charge, $`K_j(W)/\binom Nj`$. These polynomials span the degrees up to $`2k`$. Since independent fair bits have zero nonempty parity moments, the required charge law matches the first $`2k`$ moments of the binomial. The converse follows by substitution, which gives $`G=I`$. The existing optimization over sectors applies to this unit-coefficient case. In particular, a mixture can have coefficient one on every label only if each component with positive weight does so as well.

The charge interval in any admissible sector has diameter at most $`r`$. Conversely, any charge law supported on an integer interval of diameter $`r`$ is physically available by taking the sector charge to be its upper endpoint and tagging sensor charge $`w`$ by the complementary idle charge. Thus $`r_*`$ is exactly the least diameter of an integer support band for the required binomial moments. A band of width $`r`$ in $`W`$ is a band of half-width $`r/\sqrt N`$ in $`X`$.

## An obstruction for every band center

Use positive-leading orthonormal polynomials $`e_j`$ for the normalized binomial law. They may be written as the sum of all products of size $`j`$ in $`N`$ independent fair signs, divided by $`\sqrt{\binom Nj}`$. Multiplication by $`X`$ adds or removes one sign from each product:

```math
Xe_j=a_j e_{j-1}+a_{j+1}e_{j+1},
\qquad a_0=a_{N+1}=0.
```

For polynomials of degree at most $`k-1`$, multiplication by $`X`$ agrees with $`J_{N,k}`$. Let $`S e_j=(-1)^j e_j`$ be parity and let $`v`$ be a top eigenvector of $`J_{N,k}`$. Since $`S J_{N,k} S=-J_{N,k}`$, the vector $`Sv`$ has eigenvalue $`-z_{N,k}`$ and is orthogonal to $`v`$. The nonzero vector $`p=v-(-1)^k S v`$ has definite parity and its degree-$`k`$ entry vanishes. It obeys

```math
\frac{\mathbb E[X^2p(X)^2]}{\mathbb E[p(X)^2]}=z_{N,k}^2,
\qquad \mathbb E[Xp(X)^2]=0.
```

The first ratio is at most $`z_{N,k}^2`$ for any polynomial of degree at most $`k-1`$ by the norm of $`J_{N,k}`$.

For a candidate charge band $`[c-h,c+h]`$ in $`X`$, the polynomial $`[h^2-(X-c)^2]p(X)^2`$ is nonnegative throughout the band. Its degree is at most $`2k`$, so its expectation must agree with the normalized binomial expectation. The displayed identities give

```math
h^2\ge c^2+z_{N,k}^2.
```

This proves the width lower bound even for asymmetric bands. The value $`z_{N,k}`$ is also the largest node of order-$`k+1`$ Gaussian quadrature for the normalized binomial law.

## An explicit sparse charge law for fixed trajectory size

The off-diagonals of $`J_{N,k}`$ tend to $`\sqrt j`$ at fixed $`k`$. Its eigenvalues converge to the distinct zeros of $`\mathrm{He}_{k+1}`$. For the order-$`k+1`$ binomial quadrature, denote its nodes by $`z_i`$ and its positive weights by $`\lambda_i`$. The weights also converge to positive constants, since they are the squared first components of normalized eigenvectors of the Jacobi matrix. Quadrature is exact through degree $`2k+1`$.

Put $`e=2/\sqrt N`$, the normalized charge-grid step. For each node $`z_i`$, round $`z_i-e`$ and $`z_i+e`$ to their nearest allowed grid points $`x_i^-`$ and $`x_i^+`$. Their individual distances from $`z_i`$ lie in $`[e/2,3e/2]`$. For large enough $`N`$ at fixed $`k`$, the pairs are disjoint and inside the physical grid. Let $`L_i^\pm`$ be the cardinal Lagrange polynomial associated with $`x_i^\pm`$ among all $`2k+2`$ grid points. Define the proposed grid weights by

```math
p_i^\pm=\mathbb E[L_i^\pm(X)]=\sum_j\lambda_j L_i^\pm(z_j).
```

The second equality is Gaussian exactness. Interpolation implies exact moment matching through degree $`2k+1`$. For $`j=i`$, the evaluation $`L_i^\pm(z_i)`$ is the linear barycentric fraction within that pair, at least $`1/4`$, multiplied by factors from remote pairs that approach one. For $`j\ne i`$, the two numerator factors from pair $`j`$ are $`O(e)`$ each, the only denominator factor approaching zero is the own-pair gap $`\Theta(e)`$, and the remaining factors stay bounded. Therefore $`L_i^\pm(z_j)=O_k(e)`$ and all $`p_i^\pm`$ are positive for sufficiently large $`N`$.

The diameter in $`X`$ is at most $`2z_{N,k}+3e`$, giving width $`\sqrt N z_{N,k}+3`$. These weights, used with the [charge-tagged probe and Gram receiver](exact-frontier.md#a-finite-semidefinite-program-and-its-receiver), give the stated construction and the fixed-$`k`$ Hermite limit.

## An integer band for growing trajectory size

For $`k\ge2`$, define

```math
C_{N,k}=\frac{4(k-1)^2}{N[1-2(k-2)/N]^2}.
```

If $`C_{N,k}\lt1`$, then an upper bound on $`r_*`$ is the smaller of $`N`$ and the first integer of the same parity as $`N`$ at or above

```math
\max\!\left\{2k,\frac{\sqrt N z_{N,k}}{\sqrt{1-C_{N,k}}}\right\}.
```

To prove the bound, use the symmetric band $`[-h,h]`$ in $`X`$, with endpoints on the grid and with at least $`2k+1`$ allowed charges. A matching probability law exists if and only if every real polynomial of degree at most $`2k`$ that is nonnegative on the allowed grid has nonnegative binomial expectation. This follows by separation from the convex hull of the moment vectors at the allowed grid points.

The grid evaluation map is injective. Restrict the cone of nonnegative polynomials to a compact slice where the grid evaluations sum to one. Its vertices must have at least $`2k`$ active zero constraints, hence exactly $`2k`$ distinct simple grid roots. For a positive leading coefficient, a polynomial with these roots has a negative interval between roots one and two, three and four, and so on. Each such pair must be adjacent. These polynomials are nonnegative on the entire charge lattice. For a negative leading coefficient, the band endpoints must both be roots because the sign outside the first and last roots is negative. The other roots again come in adjacent pairs. These are the two cases of Gale's evenness criterion for the finite moment curve.

The second case is proportional to $`(h^2-X^2)P(X)`$ for

```math
P(X)=\prod_{i=1}^{k-1}\big[(X-m_i)^2-1/N\big],
\qquad q(X)=\prod_{i=1}^{k-1}(X-m_i),
```

where $`m_i`$ are adjacent-pair midpoints. Every charge-grid point satisfies $`(X-m_i)^2\ge1/N`$. A telescoping difference of products gives the lattice inequalities

```math
0\le P(X)\le q(X)^2,\qquad
q(X)^2-P(X)\le\frac{1}{N}\sum_i\left(\frac{q(X)}{X-m_i}\right)^2.
```

Let $`A e_j=a_j e_{j-1}`$. Then $`X=A+A^\dagger`$ and the commutator $`[A-A^\dagger,X]=2[A,A^\dagger]`$ is diagonal, with entry $`2(1-2j/N)`$. For real polynomials $`u`$ of degree at most $`s\le k-2`$, the inner product is in the binomial law. Skew-adjointness of $`A-A^\dagger`$ gives, for any real $`m`$,

```math
(1-2s/N)\|u\|^2
\le \|(A-A^\dagger)u\|\,\|(X-m)u\|
\le 2\sqrt{s+1}\,\|u\|\,\|(X-m)u\|.
```

Indeed, the commutator expectation is minus twice the real part of the inner product of $`(A-A^\dagger)u`$ and $`Xu`$, and replacing $`X`$ by $`X-m`$ leaves that real part unchanged. The final bound uses the raising and lowering coefficients on the degree-$`s`$ subspace.

Apply this inequality with $`s=k-2`$ and $`u=q/(X-m_i)`$ for each $`i`$. The product bound shows $`\mathbb E[P]\ge (1-C_{N,k})\mathbb E[q^2]`$. Also $`\mathbb E[X^2P]\le\mathbb E[X^2q^2]\le z_{N,k}^2\mathbb E[q^2]`$. Hence

```math
\mathbb E[(h^2-X^2)P]\ge
\big[h^2(1-C_{N,k})-z_{N,k}^2\big]\mathbb E[q^2].
```

The stated width makes the last expression nonnegative, so every dual inequality holds. If the rounded band would extend beyond the physical grid, use the original binomial law at $`r=N`$. One can find the coefficients by a finite linear feasibility problem over the allowed charge grid. The moment hull lies in $`2k`$ dimensions, so a feasible law can use at most $`2k+1`$ charge levels. The bound measures the charged registers of the ideal receiver. Gate and routing costs depend on the collective probe and readout implementation.

In the growing-$`k`$ regime, $`z_{N,k}\le2\sqrt k`$ by row sums. Restrict the Rayleigh quotient to the top $`m+1`$ adjacent coordinates, where $`m=\lfloor\sqrt k\rfloor`$. Each off-diagonal there is at least $`\sqrt{(k-m)(1-k/N)}`$. The positive sine eigenvector of the path with that constant weight gives

```math
z_{N,k}\ge 2\sqrt{(k-m)(1-k/N)}
\cos\!\left(\frac{\pi}{m+2}\right).
```

Consequently $`z_{N,k}\sim2\sqrt k`$ and $`C_{N,k}\to0`$ when $`k\to\infty`$ with $`k=o(\sqrt N)`$. The $`2k`$ guard is inactive eventually because $`\sqrt N z_{N,k}\ge \sqrt{k(N-k+1)}`$. Rounding costs fewer than two qubits and yields the asymptotic law.

## Exact width for two affected sites

For $`N\ge4`$, the first integer $`r`$ whose square meets the applicable threshold is $`r_*(N,2)`$.

| Parity of $`N`$ | Parity of $`r`$ | Lower threshold for $`r^2`$ |
| --- | --- | ---: |
| Even | Even | $`3N-2`$ |
| Even | Odd | $`3N+3`$ |
| Odd | Even | $`3N+1`$ |
| Odd | Odd | $`3N`$ |

To derive the table, use the unnormalized grid $`Y=2W-N`$. Then $`\mathbb E[Y^2]=N`$, $`\mathbb E[Y^4]=N(3N-2)`$, and the odd moments vanish. In a band $`[c-r,c+r]`$, $`c+r`$ has the parity of $`N`$. By the dual classification the nontrivial polynomials are $`[r^2-(Y-c)^2][(Y-m)^2-1]`$ with an interior adjacent-pair midpoint $`m`$. The midpoint has the parity opposite to $`N`$ and lies in $`[c-r+3,c+r-3]`$. The test is

```math
(r^2-c^2)(N+m^2-1)\ \ge\ N(3N+m^2-3+4cm).
```

The continuum bound gives $`r^2\ge3N-2`$, so $`r\ge4`$. By symmetry take $`c\ge0`$.

- **Even, even.** The continuum bound is necessary. At $`c=0`$ and $`r^2\ge3N-2`$, the strongest test has $`m^2=1`$, and all other tests hold because the difference between the two sides grows with $`m^2`$.
- **Even, odd.** Set $`m=c`$ for necessity. The required threshold $`x+N(3N+5x-3)/(N+x-1)`$ grows with $`x=c^2\ge1`$. At $`c=1`$ the threshold is $`3N+3`$. The quadratic difference between the two sides has its real minimum at $`m=2N/(r^2-1-N)\in[0,1]`$ for those widths, so $`m=1`$ attains its smallest allowed value.
- **Odd, even.** Test $`m=c-1`$. The bound exceeds $`3N+1`$ by $`c^2-1+2Nm(2c-m)/(N+m^2-1)\ge0`$. At $`c=1`$ and $`r^2=3N+1`$ the quadratic difference vanishes at $`m=0,2`$ and is nonnegative at every other even $`m`$. It increases when $`r^2`$ increases.
- **Odd, odd.** Testing $`m=c`$ gives $`r^2\ge3N+c^2+2Nc^2/(N+c^2-1)`$. At $`c=0`$ the strongest test is $`m=0`$. This yields $`3N`$.

The centers used for sufficiency, $`c=0`$ and $`c=1`$, fit the physical grid for the requested parity and $`r\le N`$. As a finite example, $`N=16`$ requires eight idle qubits for two affected sites. Seven would clear the continuum lower bound but fails the integer-band moment test.

The [related work](../references/RELATED_WORK.md#orthogonal-polynomials-and-finite-charge-moments) identifies the standard quadrature and moment tools. The [finite checks](../verification/README.md) exercise the integer width rule and the sparse construction. The model retains exact label correctness, a common unknown angle, and ideal total-number-conserving operations.
