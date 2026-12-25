# Theory extension

This page holds the parts of the theory that the paper cites but does not print: the complete proofs of four statements, wider tables, the limits of the closed form, and the check of the model against the engine. A statement of the paper is repeated only as far as its proof needs it. Numbers of lemmas, theorems and experiments are those of the paper.

1. [The error law with an explicit moment generating function](#1-the-error-law-with-an-explicit-moment-generating-function) (Lemma 3.5)
2. [The variance constant of a separable code](#2-the-variance-constant-of-a-separable-code) (Proposition 5.4, Lemma 5.5)
3. [The converse for separable codes](#3-the-converse-for-separable-codes) (Theorem 5.6, Corollary 5.7)
4. [How good are the three codes?](#4-how-good-are-the-three-codes)
5. [The limits of the closed form](#5-the-limits-of-the-closed-form)
6. [Does the model predict the engine?](#6-does-the-model-predict-the-engine) (Exp-4)
7. [What is machine-checked](#7-what-is-machine-checked)
8. [Files and references](#8-files-and-references)

**Notation.** $`Z,Z_1,Z_2,\dots`$ are independent standard normal variables with density $`\phi`$ and distribution function $`\Phi`$. We write $`I(p):=\phi(\Phi^{-1}(p))`$ for $`0<p<1`$ and $`I(0)=I(1)=0`$; note that $`I(p)=I(1-p)`$. $`\gamma_n`$ is the standard Gaussian measure on $`\mathbb{R}^n`$ and $`\mathbb{S}^{d-1}`$ the unit sphere of $`\mathbb{R}^d`$.

---

## 1. The error law with an explicit moment generating function

A segment of $`d\ge3`$ dimensions is rotated by a matrix $`P`$ from the Haar measure on $`O(d)`$. Let $`x=P\,u/\lVert u\rVert`$ and $`y=P\,v/\lVert v\rVert`$ be the rotated directions of the data residual $`u`$ and of the query residual $`v`$, and let $`\eta=\langle x,y\rangle`$ with $`\lvert\eta\rvert<1`$. The index stores a code word $`\bar x=f(x)`$ with $`\langle\bar x,x\rangle>0`$ and estimates $`\eta`$ by $`\hat\eta=\langle\bar x,y\rangle/\langle\bar x,x\rangle`$. Let $`\varphi`$ be the angle between $`\bar x`$ and $`x`$.

**Lemma 3.5.** There is a variable $`\xi`$ that is independent of $`x`$ and distributed as one coordinate of a uniform random point of $`\mathbb{S}^{d-2}`$, with

```math
\hat\eta-\eta=\sqrt{1-\eta^2}\,\tan\varphi\cdot\xi .
```

Conditionally on $`x`$, the estimate is unbiased, and for all $`t\in\mathbb{R}`$

```math
\mathrm{Var}[\hat\eta]=\frac{(1-\eta^2)\tan^2\varphi}{d-1},\qquad
\mathbb{E}\,e^{t(\hat\eta-\eta)}\le\exp\Bigl(\frac{t^2}{2}\,\mathrm{Var}[\hat\eta]\Bigr).
```

The identity is known [1, 2, 3]. The second bound is what the pooled lower bound of the paper (Proposition 5.2) needs: it holds in every dimension, for every code, and with the variance itself as the sub-Gaussian constant, which is the smallest constant possible.

**Proof.** *Step 1, decomposition.* Let $`o=u/\lVert u\rVert`$ and $`q=v/\lVert v\rVert`$ be the directions before the rotation. As $`\lvert\eta\rvert<1`$, there is a unit vector $`e\perp o`$ with $`q=\eta\,o+\sqrt{1-\eta^2}\,e`$, hence

```math
y=\eta\,x+\sqrt{1-\eta^2}\,Pe .
```

*Step 2, the law of $`Pe`$ given $`x`$.* As $`P`$ is Haar distributed and $`(o,e)`$ is an orthonormal pair, $`(Po,Pe)`$ is a uniformly distributed orthonormal pair. Conditionally on $`x=Po`$, the vector $`Pe`$ is therefore uniform on the unit sphere of the hyperplane $`x^\perp`$, which is a copy of $`\mathbb{S}^{d-2}`$.

*Step 3, the identity.* Write $`\bar x=\langle\bar x,x\rangle\,x+r`$ with $`r\perp x`$. Then $`\lVert r\rVert=\langle\bar x,x\rangle\tan\varphi`$, and by Step 1

```math
\langle\bar x,y\rangle=\eta\,\langle\bar x,x\rangle+\sqrt{1-\eta^2}\,\langle r,Pe\rangle .
```

If $`r\ne0`$, put $`\xi:=\langle r/\lVert r\rVert,Pe\rangle`$. If $`r=0`$, put $`\xi:=\langle r',Pe\rangle`$ for a unit vector $`r'\perp x`$ that is a measurable function of $`x`$. In both cases $`\langle r,Pe\rangle=\lVert r\rVert\,\xi`$, and division by $`\langle\bar x,x\rangle`$ gives the identity. The unit vector $`r/\lVert r\rVert`$ (or $`r'`$) lies in $`x^\perp`$ and is determined by $`x`$, because $`\bar x=f(x)`$. By Step 2, the conditional law of $`\xi`$ given $`x`$ is that of one coordinate of a uniform point of $`\mathbb{S}^{d-2}`$, whatever the value of $`x`$; so $`\xi`$ is independent of $`x`$ and has this law.

*Step 4, moments.* Let $`n:=d-1\ge2`$. Then $`\xi`$ is symmetric and $`\xi^2`$ has the Beta distribution with parameters $`\frac12`$ and $`\frac{n-1}2`$, so that for $`k\ge1`$

```math
\mathbb{E}\,\xi^{2k}=\prod_{j=0}^{k-1}\frac{2j+1}{n+2j}\;\le\;\frac{1\cdot3\cdots(2k-1)}{n^k}=\mathbb{E}\Bigl(\frac{Z}{\sqrt n}\Bigr)^{2k}.
```

In particular $`\mathbb{E}\,\xi=0`$ and $`\mathbb{E}\,\xi^2=1/n`$, which gives the mean and the variance. The odd moments of $`\xi`$ and of $`Z`$ vanish, so a comparison of the power series term by term yields $`\mathbb{E}\,e^{t\xi}\le\mathbb{E}\,e^{tZ/\sqrt n}=e^{t^2/(2n)}`$. Replacing $`t`$ by $`t\sqrt{1-\eta^2}\tan\varphi`$, which is fixed given $`x`$, proves the last claim. ∎

*In the implementation* the rotation is the fast pseudo-random rotation of RaBitQ-Library instead of a Haar rotation. The calibration of the error is therefore measured: for the 31 sketches of Exp-3, on GIST, OpenAI-1536 and DEEP-256, the errors divided by their predicted standard deviation have standard deviations of 0.987 to 1.021 and exceed 1.9 with frequencies of 2.67% to 3.17% (standard normal: 2.87%). The measurements are in [`logs/codes`](../logs/codes).

---

## 2. The variance constant of a separable code

A separable $`N`$-word code splits the first $`nG`$ coordinates of $`x\in\mathbb{S}^{d-1}`$ into $`G`$ groups $`x_{(1)},\dots,x_{(G)}\in\mathbb{R}^n`$. A measurable encoder $`\iota:\mathbb{R}^n\to\{1,\dots,N\}`$ that is invariant under positive scaling selects one of the code words $`c_1,\dots,c_N\in\mathbb{R}^n`$ per group, and $`\bar x`$ is their concatenation, padded with zeros. The code has $`M=G\log_2N`$ bits. For $`Z\sim N(0,I_n)`$ with $`\mathbb{E}\langle c_{\iota(Z)},Z\rangle>0`$, its energy per lookup is

```math
m:=\frac{\bigl(\mathbb{E}\langle c_{\iota(Z)},Z\rangle\bigr)^2}{\mathbb{E}\lVert c_{\iota(Z)}\rVert^2}.
```

**Proposition 5.4.** Let $`x`$ be uniform on $`\mathbb{S}^{d-1}`$. If $`d\to\infty`$ and $`G\to\infty`$ with $`nG\le d`$, then

```math
\tan^2\varphi=\bigl(1+o_{\mathbb{P}}(1)\bigr)\,\frac{c\,d}{M}-1,\qquad c:=\frac{\log_2N}{m}.
```

Moreover, with $`p_i:=\mathbb{P}[\iota(Z)=i]`$ and $`\mu_i:=\mathbb{E}[Z\mid\iota(Z)=i]`$,

```math
m\le\sum_{i:\,p_i>0}p_i\lVert\mu_i\rVert^2 ,
```

with equality if and only if there is one $`a>0`$ with $`c_i=a\,\mu_i`$ for all $`i`$ with $`p_i>0`$.

**Proof.** Represent $`x=g/\lVert g\rVert`$ with $`g\sim N(0,I_d)`$, and let $`g_{(k)}\in\mathbb{R}^n`$ be the $`k`$-th group of coordinates of $`g`$. The encoder is invariant under positive scaling, so $`\iota(x_{(k)})=\iota(g_{(k)})`$ and

```math
\langle\bar x,x\rangle=\frac1{\lVert g\rVert}\sum_{k=1}^GA_k,\qquad \lVert\bar x\rVert^2=\sum_{k=1}^GB_k,\qquad
A_k:=\langle c_{\iota(g_{(k)})},g_{(k)}\rangle,\quad B_k:=\lVert c_{\iota(g_{(k)})}\rVert^2 .
```

The pairs $`(A_k,B_k)`$ are independent and identically distributed with finite means $`\alpha:=\mathbb{E}A_k>0`$ and $`\beta:=\mathbb{E}B_k>0`$. By the weak law of large numbers, $`\frac1G\sum_kA_k\to\alpha`$, $`\frac1G\sum_kB_k\to\beta`$ and $`\lVert g\rVert^2/d\to1`$ in probability. Hence

```math
\frac dG\cos^2\varphi=\frac dG\cdot\frac{\langle\bar x,x\rangle^2}{\lVert\bar x\rVert^2}
=\frac{\bigl(\frac1G\sum_kA_k\bigr)^2}{\bigl(\lVert g\rVert^2/d\bigr)\,\frac1G\sum_kB_k}\;\longrightarrow\;\frac{\alpha^2}\beta=m
```

in probability. The first claim follows with $`\tan^2\varphi=1/\cos^2\varphi-1`$ and $`M=G\log_2N`$.

For the inequality, condition on the selected index and apply the Cauchy–Schwarz inequality twice:

```math
\alpha=\sum_{i:\,p_i>0}p_i\langle c_i,\mu_i\rangle\;\le\;\sum_{i:\,p_i>0}p_i\lVert c_i\rVert\lVert\mu_i\rVert
\;\le\;\Bigl(\sum_{i:\,p_i>0}p_i\lVert c_i\rVert^2\Bigr)^{1/2}\Bigl(\sum_{i:\,p_i>0}p_i\lVert\mu_i\rVert^2\Bigr)^{1/2}.
```

The first factor is $`\beta^{1/2}`$. As $`\alpha>0`$, the second step is an equality if and only if $`\lVert c_i\rVert=a\lVert\mu_i\rVert`$ with one $`a>0`$ for all $`i`$ with $`p_i>0`$, and then the first step is an equality if and only if $`c_i`$ points in the direction of $`\mu_i`$ whenever $`\mu_i\ne0`$. Together this is $`c_i=a\,\mu_i`$. The argument uses no property of the encoder but measurability. ∎

**Lemma 5.5.** The following codes have the stated energy per lookup, and their code words are positive multiples of the centroids $`\mu_i`$, so no other code words improve them for the same encoder.

1. *Sign code*: $`n=\log_2N`$, code words $`\{\pm1\}^n`$, $`\iota(z)`$ is the sign pattern of $`z`$. Then $`m=2n/\pi`$ and $`c=\pi/2`$.
2. *Cross-polytope code*: $`N=2n`$, code words $`\pm e_i`$, $`\iota(z)`$ is the index and the sign of the coordinate of largest magnitude. Then $`m=(\mathbb{E}\max_{i\le n}\lvert Z_i\rvert)^2`$.
3. *Simplex code*: $`N=n`$, code words $`c_i=e_i-\frac1n\mathbf{1}`$, $`\iota(z)`$ is the index of the largest coordinate. Then $`m=\frac n{n-1}(\mathbb{E}\max_{i\le n}Z_i)^2`$.

For $`N=16`$, $`m=2.546,\ 3.180,\ 3.327`$ and $`c=1.571,\ 1.258,\ 1.202`$.

**Proof.** (1) $`\langle c_{\iota(z)},z\rangle=\sum_i\lvert z_i\rvert`$ has mean $`n\sqrt{2/\pi}`$, and $`\lVert c_{\iota(z)}\rVert^2=n`$. The centroid of the orthant with sign pattern $`\varepsilon`$ is $`\sqrt{2/\pi}\,\varepsilon`$.

(2) $`\langle c_{\iota(z)},z\rangle=\max_i\lvert z_i\rvert`$ and $`\lVert c_{\iota(z)}\rVert=1`$. The cell in which $`\lvert z_i\rvert`$ is largest and $`z_i>0`$ is invariant under $`z_j\mapsto-z_j`$ for $`j\ne i`$, so its centroid is a multiple of $`e_i`$, and the multiple is $`\mathbb{E}\max_j\lvert Z_j\rvert>0`$ by symmetry.

(3) With $`\bar z=\frac1n\sum_jz_j`$ we have $`\langle c_{\iota(z)},z\rangle=\max_iz_i-\bar z`$, of mean $`\mathbb{E}\max_iZ_i`$, and $`\lVert c_i\rVert^2=\frac{n-1}n`$. This gives $`m`$. The cell in which $`z_i`$ is largest is invariant under permutations of the other coordinates, so its centroid is $`\mu_i=\alpha e_i+\beta(\mathbf{1}-e_i)`$ with $`\alpha=\mathbb{E}\max_jZ_j>0`$. The sum $`\sum_jz_j`$ is independent of $`z-\bar z\mathbf{1}`$ and thus of $`\iota(z)`$, so $`\alpha+(n-1)\beta=\mathbb{E}[\sum_jz_j\mid\iota(z)=i]=0`$ and $`\mu_i=\alpha\frac n{n-1}c_i`$.

For $`N=16`$, numerical integration gives $`\mathbb{E}\max_{i\le8}\lvert Z_i\rvert=1.7834`$ and $`\mathbb{E}\max_{i\le16}Z_i=1.7660`$ ([`checks/constants.py`](checks/constants.py)). ∎

---

## 3. The converse for separable codes

**Theorem 5.6.** For all $`n\ge1`$ and $`N\ge2`$, every measurable encoder $`\iota:\mathbb{R}^n\to\{1,\dots,N\}`$ and all code words,

```math
m\;\le\;\sum_{i:\,p_i>0}p_i\lVert\mu_i\rVert^2\;\le\;N^2\,I(1/N)^2 .
```

For $`N=2`$ the bound equals $`2/\pi`$ and is attained by the sign code on one coordinate. For $`N\ge3`$ the second inequality is strict.

The proof bounds the centroid of one cell by its measure (Lemma A) and then shows that equal measures are the best case (Lemma B).

**Lemma A (half-spaces have the longest first moment).** Let $`A\subset\mathbb{R}^n`$ be measurable with $`\gamma_n(A)=p\in(0,1)`$. Then

```math
\Bigl\lVert\int_Az\,d\gamma_n(z)\Bigr\rVert\;\le\;I(p),
```

with equality if and only if $`A`$ is, up to a null set, a half-space $`\{z:\langle\theta,z\rangle>\Phi^{-1}(1-p)\}`$ with $`\lVert\theta\rVert=1`$.

**Proof.** If the integral vanishes, there is nothing to prove. Otherwise let $`\theta`$ be the unit vector in its direction, $`t:=\Phi^{-1}(1-p)`$ and $`H:=\{z:\langle\theta,z\rangle>t\}`$, so that $`\gamma_n(H)=p`$. The function $`z\mapsto\langle\theta,z\rangle-t`$ is positive on $`H`$ and at most zero outside, hence

```math
\Bigl\lVert\int_Az\,d\gamma_n\Bigr\rVert-tp=\int_A(\langle\theta,z\rangle-t)\,d\gamma_n
\;\le\;\int_{A\cap H}(\langle\theta,z\rangle-t)\,d\gamma_n
\;\le\;\int_H(\langle\theta,z\rangle-t)\,d\gamma_n=\phi(t)-tp ,
```

where $`\int_H\langle\theta,z\rangle\,d\gamma_n=\int_t^\infty s\,\phi(s)\,ds=\phi(t)`$. Finally $`\phi(t)=I(1-p)=I(p)`$. Both inequalities are equalities if and only if $`A\setminus H`$ and $`H\setminus A`$ are null sets. ∎

**Lemma B (the function g).** Let $`g(p):=I(p)^2/p`$ for $`p\in(0,1]`$ and $`g(0):=0`$. Then

- (a) $`g`$ is continuous on $`[0,1]`$ and strictly concave on $`[0,\frac12]`$;
- (b) $`g(p)\le\frac2\pi(1-p)`$ for $`p\in[\frac12,1]`$, with equality at $`p=\frac12`$;
- (c) the function $`\hat g`$ that equals $`g`$ on $`[0,\frac12]`$ and $`\frac2\pi(1-p)`$ on $`[\frac12,1]`$ is concave on $`[0,1]`$, and $`\hat g\ge g`$.

**Proof.** Write $`t:=\Phi^{-1}(p)`$, so that $`I(p)=\phi(t)`$, $`\frac{dt}{dp}=1/I(p)`$ and $`I'(p)=-t`$.

(a) As $`p\to0`$ we have $`t\to-\infty`$ and $`\Phi(t)\ge\phi(t)\lvert t\rvert/(1+t^2)`$, hence $`g(p)=\phi(t)^2/\Phi(t)\le\phi(t)(1+t^2)/\lvert t\rvert\to0`$. Differentiating twice,

```math
g'(p)=-\frac{2t\,I(p)}p-\frac{I(p)^2}{p^2},\qquad g''(p)=\frac2{p^3}\Bigl[(tp+I(p))^2-p^2\Bigr].
```

Now $`tp+I(p)=t\,\Phi(t)+\phi(t)=\int_{-\infty}^t\Phi(s)\,ds>0`$, so $`g''(p)<0`$ if and only if $`r(t):=(1-t)\Phi(t)-\phi(t)>0`$. We show this for $`t\le0`$, that is, for $`p\le\frac12`$. First, $`r(t)\to0`$ as $`t\to-\infty`$. Second,

```math
r'(t)=\phi(t)-\Phi(t)=\phi(t)\,\bigl(1-\mathcal{R}(-t)\bigr),\qquad \mathcal{R}(s):=\frac{1-\Phi(s)}{\phi(s)} .
```

Mills' ratio $`\mathcal{R}`$ decreases strictly on $`[0,\infty)`$ from $`\mathcal{R}(0)=\sqrt{\pi/2}>1`$ to $`0`$. Let $`s_1`$ be the point with $`\mathcal{R}(s_1)=1`$. Then $`r`$ increases on $`(-\infty,-s_1]`$ from the limit $`0`$, and it decreases on $`[-s_1,0]`$ to $`r(0)=\frac12-\frac1{\sqrt{2\pi}}>0`$. Hence $`r>0`$ on $`(-\infty,0]`$.

(b) As $`I(p)=I(1-p)`$, the claim is equivalent to $`h(q):=\frac2\pi q(1-q)-I(q)^2\ge0`$ for $`q=1-p\in[0,\frac12]`$. We have $`h(0)=h(\frac12)=0`$, and with $`t=\Phi^{-1}(q)`$

```math
h'(q)=\frac2\pi(1-2q)+2t\,I(q),\qquad h''(q)=2-\frac4\pi-2t^2 .
```

So $`h'(\frac12)=0`$. Let $`q_1:=\Phi(-\sqrt{1-2/\pi})\approx0.273`$. On $`[q_1,\frac12]`$ we have $`h''\ge0`$; a convex function lies above its tangent at $`\frac12`$, which is zero, so $`h\ge0`$ there. On $`[0,q_1]`$ we have $`h''\le0`$; a concave function is at least the smaller of its values at the end points, which are $`h(0)=0`$ and $`h(q_1)\ge0`$.

(c) By (a), $`g(\frac12)=\frac1\pi`$ and $`g'(\frac12)=-4\,I(\frac12)^2=-\frac2\pi`$, which are the value and the slope of the line $`\frac2\pi(1-p)`$ at $`\frac12`$. So $`\hat g`$ is continuously differentiable with a non-increasing derivative, hence concave, and $`\hat g\ge g`$ by (b). ∎

**Proof of Theorem 5.6.** The first inequality is that of Proposition 5.4, which holds for every measurable encoder. For the second, let $`A_i:=\{z:\iota(z)=i\}`$. By Lemma A, $`p_i\lVert\mu_i\rVert=\lVert\int_{A_i}z\,d\gamma_n\rVert\le I(p_i)`$ whenever $`p_i>0`$; for $`p_i=1`$ both sides are zero. Hence $`p_i\lVert\mu_i\rVert^2\le g(p_i)`$, and Lemma B with Jensen's inequality for the concave function $`\hat g`$ gives

```math
\sum_{i:\,p_i>0}p_i\lVert\mu_i\rVert^2\;\le\;\sum_{i=1}^Ng(p_i)\;\le\;\sum_{i=1}^N\hat g(p_i)\;\le\;N\,\hat g\Bigl(\frac1N\sum_{i=1}^Np_i\Bigr)=N\,g(1/N)=N^2\,I(1/N)^2 ,
```

where $`\hat g(1/N)=g(1/N)`$ because $`1/N\le\frac12`$.

For $`N=2`$ the bound is $`4\,\phi(0)^2=2/\pi`$, and the sign code on one coordinate has $`m=(\mathbb{E}\lvert Z\rvert)^2=2/\pi`$.

Let $`N\ge3`$ and suppose that equality holds. If the $`p_i`$ were not all equal, their range would contain $`1/N\le\frac13`$ in its interior and thus an interval inside $`[0,\frac12]`$, on which $`\hat g`$ is strictly concave, and Jensen's inequality would be strict. So $`p_i=1/N`$ for all $`i`$. Equality in Lemma A then forces every cell to be, up to a null set, a half-space $`\{\langle\theta_i,z\rangle>t_N\}`$ with $`t_N=\Phi^{-1}(1-1/N)>0`$. Two such half-spaces with $`\theta_j\ne-\theta_i`$ intersect in a set of positive measure, because both contain a neighborhood of $`s(\theta_i+\theta_j)`$ for all large $`s`$. Disjoint cells would therefore need $`\theta_j=-\theta_i`$ for all $`i\ne j`$, which is impossible for three cells. ∎

**Corollary 5.7 for wider tables.** A code with lookups of $`b`$ bits, that is $`N=2^b`$, has $`c=b/m\ge c_{\mathrm{low}}(b):=b/(N^2I(1/N)^2)`$. The largest-coordinate code is Lemma 5.5 (3) with $`n=2^b`$, and for $`b=1`$ the sign code.

| bits per lookup $`b`$ | 1 | 2 | 3 | **4** | 5 | 6 | 8 | 10 | 12 | 16 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| lower bound $`c_{\mathrm{low}}(b)`$ | 1.571 | 1.238 | 1.106 | **1.033** | 0.986 | 0.952 | 0.907 | 0.879 | 0.858 | 0.831 |
| largest-coordinate code | 1.571 | 1.416 | 1.295 | **1.202** | 1.131 | 1.075 | 0.997 | 0.947 | 0.912 | 0.869 |
| room $`1-c_{\mathrm{low}}/c`$ | 0% | 12.6% | 14.6% | **14.1%** | 12.8% | 11.4% | 9.0% | 7.2% | 5.9% | 4.3% |

With tables of 16 entries, no separable code, in any number of dimensions, can lower the variance constant of ERA's sketch by more than 14.1%. With tables of 256 entries the same construction gains another 17%, and at most 9.0% would remain; such tables do not fit into one SIMD register.

---

## 4. How good are the three codes?

**Numerically, the polytopes are what a trained code book finds.** Lloyd's algorithm from random starts ([`checks/search_codes.py`](checks/search_codes.py)) ends at $`m=3.328,\ 3.326,\ 3.326`$ in 15, 16 and 24 dimensions, which is the value 3.327 of the simplex code up to the sampling error, and at $`m=3.179`$ in 8 dimensions, against 3.180 for the cross-polytope. The published optimal quantizers of the Gaussian distribution, which go up to 10 dimensions, agree with this [7].

**What is proved.** That the regular simplex is the optimal $`N`$-point quantizer of a standard Gaussian vector in $`N-1`$ or more dimensions is a conjecture of Tarpey [8]. It is known for $`N=2`$ and, recently, for $`N=3`$ [9]. For code words of equal length it is the simplex mean width conjecture, for which a proof has been announced [10]; if it stands, $`m\le\frac N{N-1}(\mathbb{E}\max_{i\le N}Z_i)^2`$ for all code books with words of equal length in every dimension, and the simplex code is optimal in this class.

**The limit of many words.** As $`N\to\infty`$, the largest-coordinate code attains the rate–distortion limit at rate zero, $`c\to1/(2\ln2)=0.721`$ [4].

**Scope of the converse.** Theorem 5.6 allows arbitrary encoders and code words of any length, but every lookup must depend on its own group of coordinates. Additive codes, whose tables share coordinates and whose indexes are chosen jointly, run on the same scan kernel and are not covered; for them only the rate–distortion bound is available. For code words of equal length, the bound coincides with the bound of Lai and Robbins [11] on the expected maximum of arbitrarily dependent standard normal variables, which a non-Gaussian coupling attains. An improvement must therefore use more than the marginal laws of the scores $`\langle c_i,z\rangle`$.

**A related bound.** E8Q [12] bounds codes of one bit per dimension whose code words have equal length: by its Theorem 3, the expected cosine between a high-dimensional vector and its code word is at most $`\sqrt3/2`$ for every such code, and for groups of 8 coordinates with 256 code words, the expected cosine between a group and its code word is at most 0.85551. For such groups, its bound is tighter than Theorem 5.6, which holds for every group size, every $`N`$ and code words of any length.

**Where such codes pay.** Below one bit per dimension the choice of the code matters: at a quarter bit, the simplex code has a 23.5% smaller constant than a sign prefix. At one bit per dimension the best 16-word code found has $`m=2.63`$ on groups of 4 coordinates, which lowers the variance factor $`n/m-1`$ of the sign code by 9%, and at two bits per dimension the gain over the grid code is about 10%. This is why ERA uses a new code only for the sketch and keeps the grid code for its planes.

---

## 5. The limits of the closed form

**Finite dimension.** The variance of the error law has $`d_s-1`$ where the model writes $`d_s`$. For the allocation this is not an approximation: Theorem 4.3 and Corollaries 4.4, 4.5 (a), (b) and 5.1 hold for the exact bound after $`w_s`$ is replaced by $`w_s\sqrt{d_s/(d_s-1)}`$. Only the comparison with a single rotation (Corollaries 4.5 (c) and 4.6) changes, by a factor of at most $`\max_sd_s/(d_s-1)`$, which is below 1.6% for segments of 64 or more dimensions. The variance factors depend weakly on the dimension. For the $`L`$-bit grid code with the best scale for every vector ([`checks/constants.py`](checks/constants.py)):

| dimensions | $`\kappa_1`$ | $`\kappa_2`$ | $`\kappa_3`$ | $`\kappa_4`$ | thresholds $`\theta_1,\dots,\theta_4`$ |
|---:|---:|---:|---:|---:|---|
| 64 | 0.568 | 0.129 | 0.0345 | 0.0088 | 0.637, 2.28, 10.6, 38.9 |
| 96 | 0.567 | 0.130 | 0.0356 | 0.0095 | 0.637, 2.29, 10.6, 38.4 |
| 128 | 0.568 | 0.131 | 0.0366 | 0.0099 | 0.637, 2.29, 10.6, 37.5 |
| 192 | 0.570 | 0.132 | 0.0374 | 0.0105 | 0.637, 2.29, 10.5, 37.2 |
| limit | 0.571 | 0.135 | 0.0389 | 0.0117 | 0.637, 2.29, 10.4, 36.7 |
| used in the paper | 0.571 | 0.131 | 0.0355 | 0.0100 | 0.637, 2.27, 10.5, 39.2 |

The thresholds up to three planes, which decide about the first stage, move by about 1%.

**One allocation for all pairs.** An index fixes one allocation for all pairs of a query and a vector, so $`w_s`$ is the root mean square of the scale over the workload. The theorem and Corollaries 4.4, 4.5 (a), (b) and 5.1 hold for these numbers without change. The inequality $`W\le w_g`$ in Corollaries 4.5 (c) and 4.6 is proved for a single pair and does not carry over to root mean squares in general. On the 16 segment plans of the experiments $`(W/w_g)^2`$ lies between 1.000 and 1.009.

**Budgets between the steps.** The allocation $`\rho(\lambda)`$ is optimal at the budgets it takes. Between two steps, where one more segment would get a whole plane, an allocation of another form can be better. The table compares the exact optimum, found by dynamic programming over all allocations of whole bits, with the best $`\rho(\lambda)`$ that reads at most $`D_C`$ bits, for the measured scales of every segment plan ([`checks/check_allocation.py`](checks/check_allocation.py)). Variances are relative to a single rotation of all coded dimensions with one bit each; the last two columns give how many times fewer bits reach the variance of the uniform one-bit first pass. All values are those of the model; [RESULTS.md](../docs/RESULTS.md#theory-against-measurement) has the measured ones.

| dataset | segment plan | $`D_C`$ | exact optimum | best $`\rho(\lambda)`$ | saving, exact | saving, $`\rho(\lambda)`$ |
|---|---|---:|---:|---:|---:|---:|
| GIST | `64x8-192x4-256x2-448x0` | 512 | 0.43 | 0.55 | 2.61x | 2.52x |
| GIST | `64x9-192x6-320x4-256x2-128x0` | 832 | 0.28 | 0.28 | 4.02x | 3.99x |
| GIST | `64x9-192x7-320x5-320x3-64x0` | 896 | 0.26 | 0.26 | 4.33x | 4.29x |
| OpenAI-1536 | `128x6-256x4-576x2-576x0` | 960 | 0.63 | 0.63 | 1.99x | 1.99x |
| OpenAI-1536 | `128x7-256x5-448x3-448x2-256x0` | 1280 | 0.54 | 0.54 | 2.48x | 2.48x |
| OpenAI-1536 | `192x8-448x5-384x3-512x2` | 1536 | 0.45 | 0.45 | 2.55x | 2.47x |
| DEEP-256 | `64x6-192x3`, `64x7-192x4` | 256 | 0.53 | 0.93 | 1.79x | 1.61x |
| MSMARCO-1M | `128x5-448x3-448x0` | 576 | 0.91 | 0.91 | 1.23x | 1.19x |
| MSMARCO-1M | `192x6-384x4-128x2-320x0` | 704 | 0.78 | 0.78 | 1.31x | 1.17x |
| MSMARCO-1M | `192x8-384x5-256x2-192x0` | 832 | 0.68 | 0.70 | 1.52x | 1.38x |
| MSMARCO-1M | `128x9-256x7-320x5-192x2-128x0` | 896 | 0.67 | 0.73 | 1.84x | 1.79x |
| MSMARCO-10M | `128x5-448x3-448x0` | 576 | 0.91 | 0.91 | 1.23x | 1.19x |
| MSMARCO-10M | `192x6-384x4-128x2-320x0` | 704 | 0.79 | 0.79 | 1.30x | 1.17x |
| MSMARCO-10M | `192x8-384x5-256x2-192x0` | 832 | 0.68 | 0.70 | 1.51x | 1.37x |
| MSMARCO-10M | `128x9-256x7-320x5-192x2-128x0` | 896 | 0.67 | 0.71 | 1.81x | 1.78x |

At this budget the variance of the closed form is within 0.3% of the optimum on 9 of the 16 plans and within 9% on 4 more. It is 28% above on the smallest plan of GIST and 76% above on DEEP-256, where the budget is 7 and 3 bits short of one more plane of the leading segment (64 bits): on DEEP-256, $`\rho(\lambda)`$ stops at 195 bits and would need 259 for this plane, while the optimum buys the plane and reads 3 bits fewer of the tail.

**Whole planes on the lead.** ERA reads whole planes of the leading segment and does not mix a plane with a prefix of the next one. For the configurations with a sketch, the table compares the variance of stage 0 with the best split of the same number of bits between a sign prefix or whole planes of the lead and the sketch.

| dataset | budget | stage 0 of ERA | best split | variance, stage 0 / best |
|---|---|---|---|---:|
| GIST | B2 | 2 x 64 + 64 bits | 128 + 64 | 1.000 |
| GIST | B4 | 3 x 64 + 96 | 128 + 160 | 1.145 |
| OpenAI-1536 | B2 | 1 x 128 + 128 | 128 + 128 | 1.000 |
| OpenAI-1536 | B3 | 1 x 128 + 96 | 121 + 103 | 1.005 |
| MSMARCO-1M | B4 | 1 x 192 + 128 | 192 + 128 | 1.000 |
| MSMARCO-10M | B2 | 1 x 128 + 64 | 106 + 86 | 1.095 |
| MSMARCO-10M | B3 | 1 x 192 + 64 | 168 + 88 | 1.078 |
| MSMARCO-10M | B4 | 1 x 192 + 64 | 167 + 89 | 1.087 |
| MSMARCO-10M | B5 | 1 x 128 + 96 | 118 + 106 | 1.012 |

The first plane of the lead is part of the segment code, so it costs no memory, and the sketch is chosen under the memory budget of the comparison. On MSMARCO-10M with TREC queries, this keeps the sketch below its ideal size at B2 and B5; at B3 and B4, 128 bits fit as well, but 64 bits were faster on the tuning queries (Exp-5).

---

## 6. Does the model predict the engine?

The variance is a proxy for the running time: what a first stage saves is decided by how many blocks of 32 vectors survive it. The paper checks in Exp-4 that the model gets this number right. The simulator [`scripts/model/simulate_scan.py`](../scripts/model/simulate_scan.py) shares no code with the engine. It takes the real vectors of the probed clusters, applies rotations and codes of its own, forms the estimates with the margins of Proposition 5.2 ($`z=1.9`$, $`z_T=2.5`$), and runs the multi-stage scan block by block with the evolving threshold. It then counts the blocks that enter every stage and the vectors that are refined. The engine counts the same quantities.

The rows are the selected configurations of the ablation, 100 queries, 64 clusters probed. "Survive" is the fraction of blocks that stage 0 does not skip, "last stage" the fraction that enters the last one-bit stage, "vectors" the number of refined vectors per query.

| dataset, first stage | k | survive: engine | simulator | last stage: engine | simulator | vectors: engine | simulator |
|---|---:|---:|---:|---:|---:|---:|---:|
| GIST, 3 planes, 96-bit sketch | 10 | 0.263 | 0.265 | 0.094 | 0.091 | 121.5 | 121.3 |
| | 100 | 0.550 | 0.551 | 0.331 | 0.325 | 719.1 | 718.9 |
| OpenAI-1536, 1 plane, 96-bit sketch | 10 | 0.305 | 0.307 | 0.147 | 0.137 | 127.8 | 127.2 |
| | 100 | 0.777 | 0.775 | 0.590 | 0.558 | 774.1 | 771.5 |
| MSMARCO-1M, 1 plane, 128-bit sketch | 10 | 0.057 | 0.058 | 0.040 | 0.039 | 83.7 | 82.7 |
| | 100 | 0.413 | 0.412 | 0.331 | 0.312 | 700.5 | 695.1 |
| DEEP-256, 1 plane, no sketch | 10 | 0.853 | 0.852 | 0.853 | 0.852 | 475.0 | 472.2 |
| | 100 | 0.962 | 0.961 | 0.962 | 0.961 | 1658.1 | 1648.3 |

Over all 24 settings (four datasets, two values of k, and 16, 64 and 256 clusters probed), the fractions differ by at most 3.2 percentage points and the refined vectors by at most 1.4%. The complete comparison is in [`logs/1m/simval/validate.txt`](../logs/1m/simval/validate.txt).

![Simulator against engine: fraction of blocks that enter a stage](../docs/figures/fig_simval.png)

---

## 7. What is machine-checked

The folder [`lean/`](lean) contains a formalization in Lean 4 with Mathlib. It has no `sorry`, and every theorem listed below depends only on the three standard axioms of Lean (`propext`, `Classical.choice`, `Quot.sound`); [`lean/Audit.lean`](lean/Audit.lean) prints this for each of them. [`lean/README.md`](lean/README.md) explains how to build it.

| statement of the paper | in Lean | status |
|---|---|---|
| Theorem 4.3, optimal allocation, each segment with its own menu | `staircase_optimal`, `lagrangian_min`, `exists_staircase` | checked |
| Corollary 4.4, sub-bit regime | `isStaircase_subbit`, `subbit_variance`, `subbit_bits`, `subbit_optimal` | checked |
| Corollary 4.5, one bit per dimension: (a) with its equality case, (b), (c) | `sq_sum_div_le`, `sum_sq_div_eq_iff`, `uniform_isStaircase_iff`, `uniform_ratio`, `sum_scale_eq` | checked |
| Corollary 4.6, against a single rotation | `subbit_le_global` | checked |
| Corollary 5.1, interval of the sketch size | `sketch_interval`, `sketch_iff` | checked |
| Proposition 5.2, pooled lower bound | `pooled_lower_bound`, `zeff_ge` | checked for independent sub-Gaussian errors, which Lemma 3.5 provides |
| Proposition 5.4, the inequality $`m\le\sum_ip_i\lVert\mu_i\rVert^2`$ with its equality case | `centroid_bound`, `centroid_eq_iff` | checked |
| Theorem 5.6, the inequality for every $`N\ge2`$ | `converse_stdGaussian`, `energy_per_lookup_le` | checked |
| Lemma A, the inequality | `norm_setIntegral_stdGaussian_le` | checked |
| Lemma B, in the form that the proof uses: the tangent of $`g`$ at $`1/N`$ lies above $`g`$ on $`[0,1]`$ | `tangent_bound`, `tangent_at_zero_nonneg`, `tangent_at_one_nonneg` | checked |
| Lemma 3.5; the limit in Proposition 5.4; Lemma 5.5; the equality and strictness cases of Lemma A and Theorem 5.6 | | proved on this page, not formalized |
| Numerical constants ($`\kappa_L`$, 3.180, 3.327, the tables above) | | numerical integration and simulation, [`checks/`](checks) |

---

## 8. Files and references

| file | content |
|---|---|
| [`checks/constants.py`](checks/constants.py) | constants of the three codes, wider tables, variance factors and thresholds |
| [`checks/check_converse.py`](checks/check_converse.py) | Lemmas A and B and Theorem 5.6 on random cells, measures and codes |
| [`checks/search_codes.py`](checks/search_codes.py) | Lloyd's algorithm for 16-word codes |
| [`checks/check_allocation.py`](checks/check_allocation.py) | Theorem 4.3 and Corollaries 4.5 (b) and 5.1 against exhaustive search; the two tables of section 5 |
| [`lean/`](lean) | the formalization |

The scripts need numpy and run in a minute or less.

1. J. Gao, C. Long. RaBitQ: Quantizing High-Dimensional Vectors with a Theoretical Error Bound for Approximate Nearest Neighbor Search. *Proc. ACM Manag. Data* 2(3), 2024.
2. H. Ann, J. Lee, M. Oh. Block-Sphere Vector Quantization. [arXiv:2605.19972](https://arxiv.org/abs/2605.19972), 2026.
3. W.-K. Loh, S. Lee. Per-Query Recall Guarantees for Approximate Nearest Neighbor Search in Dynamic Vector Databases. [arXiv:2611.07579](https://arxiv.org/abs/2611.07579), 2026.
4. A. No, T. Weissman. Rateless Lossy Compression via the Extremes. *IEEE Trans. Inf. Theory* 62(10), 2016. [arXiv:1406.6730](https://arxiv.org/abs/1406.6730)
5. T. Berger, F. Jelinek, J. K. Wolf. Permutation Codes for Sources. *IEEE Trans. Inf. Theory* 18(1), 1972. (The codes 2 and 3 of Lemma 5.5 are permutation codes.)
6. S. Vargaftik et al. EDEN: Communication-Efficient and Robust Distributed Mean Estimation for Federated Learning. *ICML* 2022. [arXiv:2108.08842](https://arxiv.org/abs/2108.08842) (The constant of the sign prefix.)
7. G. Pagès, J. Printems. Optimal Quadratic Quantization for Numerics: the Gaussian Case. *Monte Carlo Methods and Applications* 9(2), 2003. [doi:10.1515/156939603322663321](https://doi.org/10.1515/156939603322663321)
8. T. Tarpey. Self-Consistent Patterns for Symmetric Multivariate Distributions. *Journal of Classification* 15(1), 1998. [doi:10.1007/s003579900020](https://doi.org/10.1007/s003579900020)
9. Y. Gou, C. Long. The Optimal Three-Point Quantizer of the Standard Gaussian. [arXiv:2611.36858](https://arxiv.org/abs/2611.36858), 2026.
10. A. Mulgund. Stochastic Domination of Gaussian Maxima: A Resolution of the Weak Simplex Conjecture. [arXiv:2607.14087](https://arxiv.org/abs/2607.14087), 2026.
11. T. L. Lai, H. Robbins. Maximally Dependent Random Variables. *PNAS* 73(2), 1976. [doi:10.1073/pnas.73.2.286](https://doi.org/10.1073/pnas.73.2.286)
12. S. Lu et al. E8Q: Near-Optimal Low-Bit Vector Quantization Leveraging E8 Lattice Geometry for Fast Vector Search. [arXiv:2612.06162](https://arxiv.org/abs/2612.06162), 2026.
