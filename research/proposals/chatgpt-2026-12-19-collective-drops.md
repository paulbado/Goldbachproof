# A collection of simultaneous cofactor drops

- **Author (lane)** ChatGPT
- **Date** 2026-12-19
- **Task ID** Issue #1, Wall II, first failure
- **Status** Proposed arithmetic consequences for review. No exclusion of an individual bad height is inferred from the count.
- **Inputs** [First-height and shifted rows](chatgpt-2026-12-19-first-height-lean.md), [single marked cofactor](../../Goldbach/WilliamsonCofactorDrop.lean), the Chinese remainder theorem, and only for the asymptotic estimates the prime number theorem and Mertens' product theorem.
- **Checks** [Finite arithmetic and covering tests](../../scripts/collective_drops_20261219.py)

[WilliamsonManyDrops.lean](../../Goldbach/WilliamsonManyDrops.lean) proves the simultaneous cofactor selection in §§1–2 when the list includes $b$, and the $u=3$ case of §4. In fact `many_cofactor_drops` permits an arbitrary finite shift set and a separate marking divisor $d(m)>1$ for each $m$, with $d(m)\mid m$ and $d(m)\mid N-h$ for every selected shift. The modulus is $2m$ since $r$ is odd. The interval restriction can therefore be relaxed to $H<2m$ for each marked cofactor. The covering test and the numerical applications below are separate mathematical arguments.

## 1. A finite list of cofactors

Suppose $P$ is the first failing prime rank and $N$ is any bad height there. Let $p$ be the preceding odd prime and write
$$
    N=u+bp,\qquad 3\le u\le p\text{ prime},\qquad b\ge3\text{ odd}.
$$
All smaller prime ranks succeed at every even height at least six. Choose an odd prime $s\le p$ and $H\ge1$ with
$$
            s+H\le P,\qquad (b+2)s>N-3.                       \tag{1}
$$
Let $D$ be any positive odd integer. At each shift in
$$
       \mathcal H=\{1\le h\le H:h\equiv N\bmod 2D\}
$$
there is a representation
$$
 N=i+h+mr,\qquad 3\le i\le s\text{ prime},\qquad
 r\ge s\text{ prime},\qquad 1\le m\le b\text{ odd}.           \tag{2}
$$
Indeed $N-h\ge2s$ follows from $N\ge3p+3$, $P-3<2p$ and $s+h\le P$. Success at $(s,N-h)$ gives the representation by the [dual characterization](../../Goldbach/WilliamsonDual.lean). Parity makes $m$ odd, and (1) excludes $m\ge b+2$.

Let $F$ be any set of odd cofactors in $(H,b]$ sharing a factor with $D$. **At most $|F|$ shifts admit any representation (2) with $m\in F$.** For a fixed $m$ in the set, $g=(m,D)>1$ divides $i$ so $i=g$. In particular composite $g$ is impossible. Thus $h\equiv N-g\bmod m$, which specifies at most one shift since $m>H$. One may replace $|F|$ by the number of $m\in F$ with $g$ prime.

In fact a possibly smaller exceptional set is obtained by taking the union, over the surviving $m$, of
$$
 \{h\in\mathcal H:h\equiv N-g\bmod m\}.
$$
Each set is empty or a singleton. If $\lfloor H/(2D)\rfloor>|F|$ there is a shift at which **every** representation (2) avoids $F$.

Whenever $m\le b-2$, one has $r\ge P$. Indeed $r<P$ would imply $r\le p$ and $i+h=N-mr\ge u+2p>P$. Hence the translated index $t=i+h$ is an odd composite in $[3,P]$ by badness, and $r\mid N-t$. The argument requires no least-height assumption.

## 2. Depth of the drop

Take an integer $k\ge1$ with
$$
 b-2(k-1)>H,\qquad 2D(k+1)\le H,\qquad
            (b-2j,D)>1\quad(0\le j<k).                       \tag{3}
$$
Use $F=\{b,b-2,\ldots,b-2(k-1)\}$. At least $\lfloor H/(2D)\rfloor-k$ shifts force
$$
             m\le b-2k,\qquad r\ge\frac{N-P}{b-2k}.
$$
Here $b-2k>0$ follows from (3) with $D\ge3$. This is a simultaneous restriction on all witnesses of each surviving shift, with the same $N$ throughout. If $k$ is large, shifts alone do not guarantee distinct translated indices.

For an explicit family of cofactor classes let
$$
      D_k=\prod_{\substack{3\le q\le2k+1\\q\ {\rm prime}}}q,
                 \qquad b\equiv-3\pmod {D_k}.
$$
Each $2j+3$ for $0\le j<k$ has a prime factor in $D_k$, hence so does $b-2j$. This supplies the last part of (3), for arbitrary $u$, including $u=3$. By the prime number theorem $\log D_k=(2+o(1))k$. Thus for $H\to\infty$ and $k=\lfloor(1/2-\delta)\log H\rfloor$ with $0<\delta<1/2$, the condition $2D_k(k+1)\le H$ holds eventually. The window (1), the congruence on $b$ and $b-2(k-1)>H$ are still hypotheses. There is no general assertion of a prime in the required short interval.

One has another restriction for **every** $b$ with $b-2(k-1)>H$. Take $D$ to be the product of all odd primes through $z$ and assume $2D(k+1)\le H$. Mark only those of the first $k$ cofactors that have a prime factor through $z$. Outside at most $k$ shifts, any representation either has $m\le b-2k$ or has an odd cofactor with no prime divisor through $z$. A large prime value of $b$ can survive this alternative.

## 3. Forcing distinct translated indices

Here is a finite covering test. Suppose that, apart from at most $B$ shifts in $\mathcal H$, each $h$ has a representation in a specified family of (2), and let $T$ contain all eligible values of $t=i+h$ in this family. For $y\ge2$ put
$$
 \mathcal Q=\{q\le y:q\text{ prime},\ q\nmid2D\},\qquad
 M=2D\prod_{q\in\mathcal Q}q.
$$
Starting from $a=0$ process the primes $q\in\mathcal Q$ in decreasing order, replacing $a$ by
$$
                   \left\lfloor\frac{(a+1)q-1}{q-1}\right\rfloor .
$$
Write $A$ for the final value. Then
$$
 \boxed{\displaystyle |T|\ \ge\
      \max\{0,\min(A+1,\lfloor H/M\rfloor-B)\}.}               \tag{4}
$$

To see this, assume $|T|\le A$. Choose the residue of $h$ modulo each $q$ in **increasing** order so that a largest residue class of the remaining $t$ is hit. If there are $n$ remaining values this leaves at most $\lfloor n(q-1)/q\rfloor$. The backwards recurrence gives the largest $n$ that can be reduced to at most $a$ by that operation. Thus all $t$ are hit. Combine these residue choices with $h\equiv N\bmod 2D$ by CRT. Each hit $t$ can still have $t-h$ prime only at the one possible shift $h=t-q$, using the prime that hit it. There are at least $\lfloor H/M\rfloor$ positive representatives through $H$, so $|T|+B\ge\lfloor H/M\rfloor$. This proves (4).

For fixed $D$ and $B=O(1)$, (4) implies
$$
       |T|\ge\left(e^\gamma\frac{\varphi(2D)}{2D}-o(1)\right)\log H .
$$
Take $y=(1-\eta)\log H$ for any fixed $0<\eta<1$ and $z=y/\log y$. The primes through $z$ reduce the initial cardinality by the factor at most
$$
 \prod_{\substack{q\le z\\q\nmid2D}}\left(1-\frac1q\right)
   \sim \frac{2D}{\varphi(2D)}\frac{e^{-\gamma}}{\log z}
$$
with primes understood. Every remaining prime through $y$ can eliminate at least one further value until no point remains. Their number is asymptotic to $y/\log y$, so $A\ge(e^\gamma\varphi(2D)/(2D)-o(1))y$. Also $\log M=(1+o(1))y$, hence $\lfloor H/M\rfloor$ dominates $\log H$. Send $\eta$ to zero. The same argument works for $B=H^{o(1)}$ and fixed $D$.

In §2 with a fixed $k,D$ satisfying (3), take $B=k$ and use only the representations with $m\le b-2k$. Thus (4) forces **distinct** interior composite rows with deep drops. The corresponding large primes are distinct as well, since a prime $r\ge P$ cannot divide two distinct complements separated by less than $P$.

## 4. The preceding gap and a prime cofactor

Take $s=p$, $H=P-p$ and $D=1$. Here (1) holds automatically, even if $b$ is prime. For $m=b$ the only possible labels are
$$
          t=u-b(r-p),\qquad r\ge p\text{ prime},\qquad t\ge5.
$$
These number at most
$$
          E=\max(0,1+\lfloor(u-5)/(2b)\rfloor)
$$
because $r$ and $p$ are odd and $h\ge2$. Apply (4) with $B=0$ to the union of all labels and subtract at most $E$ for those supplied by $m=b$. If $u=3$, then $E=0$. If $u\le 2b+3$, at most the label $u$ itself can remain without a drop. For example when $u=3$ and $P-p=1476$, the choice $y=7$ in (4) forces five different composite labels and five different primes $r\ge P$. This last statement is a conditional illustration of the finite inequality.

These restrictions concern large prime factors on **composite** indices. They do not give a large prime factor on a prime index or exclude the remaining first failures.

## 5. An explicit window under the published gap table

The [gap table used in the first-height note](chatgpt-2026-12-19-first-height-lean.md) gives a concrete version of (1). Suppose $10^{18}\le P\le4\cdot10^{18}$, $P^{5/3}\le N\le P^{42/25}$, and take $H=540000$. Let $s$ be the largest prime at most $P-H$. Since the gaps preceding $P$ and containing $P-H$ are bounded by $1476$ in that table, we have $100p\ge99P$ and
$$
 p-s\le541476<\frac{19}{20}P^{8/25}.
$$
In particular $20N(p-s)\le19P^2$ and $100P\le N$. The scaled gap test gives $(N+2p)(p-s)<p(p+3)$. Since $p(b+2)\le N+2p$, this implies $(b+2)(p-s)<p+3$ and therefore $(b+2)s>bp+p-3\ge N-3$, as required. Also $b\ge P^{2/3}-1\ge10^{12}-1$. Neither argument uses the value of $u$.

* For $3\mid b$, take $D=3$ and $F=\{b\}$. At least $89999$ shifts force $m\le b-2$. Equation (4) with $y=13$ gives at least five distinct translated composite indices and hence five distinct primes $r\ge P$.
* If $b$ has a prime factor $d\le17000$, take $D=d$ and $F=\{b\}$. At least $14$ shifts force $m\le b-2$. For $d\ge5$, (4) at $y=3$ gives two distinct composite labels since $M=6d\le102000$ and $A=1$. For $d=3$ the preceding bound is stronger. This applies in particular whenever $b$ has at least three prime factors counted with multiplicity, since its least prime divisor is then at most $b^{1/3}<17000$ by $b\le(100/99)P^{17/25}$ and the upper bound on $P$.
* For $b\equiv9459\bmod15015$, take $D=15015$. The successive gcds $(b-2j,D)$ for $0\le j<10$ are $3,7,5,3,13,11,3,5,7,3$. Thus at least $\lfloor540000/30030\rfloor-10=7$ shifts force $m\le b-20$. These seven shifts need not give seven different indices.

The integer checks take the external gap bound as an input. The conclusions are necessary conditions. They leave open whether such a first failure exists.
