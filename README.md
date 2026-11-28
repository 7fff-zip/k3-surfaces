# K3 surfaces in PARI/GP

For a family over Q(C)(T), start GP in its `QCT/` directory and load the file named for the discriminant. For example, run `read("1032.gp")` in `1032/QCT/` to load the genus-2 family.

For a fixed surface over Q(T), start GP in the directory listed below and run its load command. Use `surface()` for the coefficients and `sections()` for the saved sections.

| Discriminant | Coefficient-curve point | Directory | GP load command | Saved sections |
| --- | --- | --- | --- | ---: |
| 27 | — | `27/QT/` | `read("27.gp")` | 1 |
| 27 | — | `27/QT/` | `read("27.1-section-cm03-27-base-change-1.gp")` | 1 |
| 27 | — | `27/QT/` | `read("27.1-section-schuett-torsion-3.gp")` | 2 |
| 440 | — | `440/QT/` | `read("440.gp")` | 10 |
| 440 | — | `440/QT/` | `read("440.13.gp")` | 13 |
| 552 | — | `552/QT/` | `read("552.gp")` | 10 |
| 552 | — | `552/QT/` | `read("552.14.gp")` | 14 |
| 588 | — | `588/QT/` | `read("588.gp")` | 10 |
| 588 | — | `588/QT/` | `read("588.13.gp")` | 13 |
| 588 | — | `588/QT/` | `read("588.14.gp")` | 14 |
| 588 | — | `588/QT/` | `read("588.15.gp")` | 15 |
| 808 | — | `808/QT/` | `read("808.gp")` | 10 |
| 808 | — | `808/QT/` | `read("808.9-sections-model-01.gp")` | 52 |
| 808 | — | `808/QT/` | `read("808.9-sections-model-02.gp")` | 54 |
| 808 | — | `808/QT/` | `read("808.14.gp")` | 14 |
| 808 | — | `808/QT/` | `read("808.15.gp")` | 15 |
| 808 | — | `808/QT/` | `read("808.16.gp")` | 16 |
| 808 | — | `808/QT/` | `read("808.14-model-01.gp")` | 14 |
| 808 | — | `808/QT/` | `read("808.15-model-01.gp")` | 15 |
| 808 | — | `808/QT/` | `read("808.14-model-02.gp")` | 14 |
| 808 | — | `808/QT/` | `read("808.15-model-02.gp")` | 15 |
| 1008 | — | `1008/QT/` | `read("1008.gp")` | 17 |
| 1032 | — | `1032/QT/` | `read("1032.gp")` | 17 |
| 1152 | `[4, 4]` | `1152/QT/` | `read("1152.17-u4-v4.gp")` | 17 |
| 1152 | `[4, -7]` | `1152/QT/` | `read("1152.17-u4-vm7.gp")` | 17 |

The original models for discriminants 27, 440, 552, 588, and 808 use the names and coordinates from the `weierstrass-surfaces` catalogue.

Discriminant 1032 also has an incidence model. Run `read("1032.incidence.gp")` in `1032/QCT/` and set `P = parameter_points[1]`. The entries of `call(parameter_relation, P)` all vanish. The calls `call(surface, concat(['T], P))` and `call(sections, concat(['T], P))` recover the fixed model and its 17 sections.

| File | Contents |
| --- | --- |
| `*.surface.gp` | `surface(...)` returns `[a1,a2,a3,a4,a6]` for `y² + a1·x·y + a3·y = x³ + a2·x² + a4·x + a6`. |
| `*.sections.gp` | `sections(...)` returns the saved affine points `[x,y]` in the same coordinates. Where provided, `independent_section_count` records the number of independent sections. |
| `*.curve.gp` | `parameter_points` lists saved rational points on the coefficient curve defined by `parameter_relation(u,v) = 0`. |

For every model, `A` and `B` give the short equation. Their coefficient vectors `A_coefficients(...)` and `B_coefficients(...)` list powers of $T$ from 8 and 12 down to zero, including leading zeros. For a family, the arguments of the coefficient functions follow `parameter_coordinates`.

Long Weierstrass models expose their five native coefficient rows through `weierstrass_coefficients(...)`, in PARI order with degree bounds 2, 4, 6, 8, 12. Use `surface(...)` with the saved sections. The short form $Y^2=X^3+A X+B$ uses $X=x+(a_1^2+4a_2)/12$ and $Y=y+(a_1x+a_3)/2$.

## Does another fibration of the same NS discriminant have higher rank?

The comparison uses rational Mordell–Weil rank and allows the elliptic fibration and its torsion subgroup to change. For a family, the coefficient is generic unless a point is specified. Run `gp -q -s 128M verify-ranks.gp` from the repository root to verify the fiber classes, section lattices and root counts. [Fibration certificates](verify-fibrations.gp)

| NS discriminant or catalogue model | Current rational rank | Rank attained at the same discriminant | Is the current rank maximal? |
| --- | ---: | ---: | --- |
| X8, generic and all three saved points | 1 | 2 | No. The maximum on this NS lattice is 2. |
| X27, default / CM base change / Schütt | 2 / 1 / 1 | 4 | No for all three. The rank-4 witness uses Schütt’s rational model of discriminant −27. |
| X440, original fibration | 9 | 13 | No. [Rank-13 equation](440/QT/440.13.surface.gp) |
| X440, rank-13 fibration | 13 | 13 | Maximality among all fibrations is undetermined here. |
| X552, original fibration | 9 | 14 | No. [Rank-14 equation](552/QT/552.14.surface.gp) |
| X552, rank-14 fibration | 14 | 14 | Maximality among all fibrations is undetermined here. |
| X588, original / rank-13 / rank-14 fibrations | 9 / 13 / 14 | 15 | No. [Rank-15 equation](588/QT/588.15.surface.gp) |
| X588, rank-15 fibration | 15 | 15 | Maximality among all fibrations is undetermined here. |
| X808, the three rank-9 models and their rank-14 and rank-15 fibrations | 9 / 14 / 15 | 16 at this discriminant | No. Rank 15 is explicit on each source, and rank 16 is explicit on the default source. |
| X808, rank-16 fibration | 16 | 16 | Maximality among all fibrations is undetermined here. |
| Rank-17 entries on X1008, X1020, X1032, X1092 and X1152, including X1152 #4239 and #3900 | 17 | 17 | Yes. Their Picard number is 19, so every fibration has rank at most $19-2=17$. |
| X1152 at $(4,4)$, fibration #6782 | 16 | 17 | No. The original fibration on the same surface has rank 17. |
| −163, X1020 at $(-18,0)$ | 11 | 11 | Yes. The maximum is 11. |
| −163, X1152 at $(1/4,-1)$ and $(1/4,7/4)$ | 10 | 11 | No. The maximum is 11. |

For X27, X440, X552, X588 and X808 the displayed higher ranks are witnesses. Each strictly exceeds the listed rational rank, which settles the maximality question without determining the largest rank in that genus. For X27 this is a comparison at fixed discriminant across rational models. For the four rank-9 discriminants the certificates produce the higher rank on the **same K3 surface over $\mathbb Q$** as the input equation. [Rank-17 bound over $\mathbb Q(T)$](https://arxiv.org/abs/0804.1558)

**How the certificates work.** Write $\mathrm{NS}=U\oplus W(-1)$, with $U$ the hyperbolic plane of the original fibration and $G$ the positive Gram matrix of $W$. For each stored pair $(p,w)$ the verifier constructs the integral isotropic class $F=(p,w^tGw/(2p),w)$ and a second integral isotropic class pairing to 1 with $F$. It takes the integral orthogonal complement of this new hyperbolic plane and enumerates its vectors of norm $-2$. Their span has rank $R$, giving a Jacobian fibration of rank $\rho-2-R$. Root reflections move the fiber class to the nef cone. On the witness surfaces the geometric NS classes are rational and the surface has a rational point, so the pencil and a section descend, and the rational rank equals the geometric rank. These are lattice certificates of existence. [Elliptic classes and computation of fibrations](https://arxiv.org/abs/2311.11766) · [Shioda–Tate](https://arxiv.org/abs/0907.0298)

For each rank-9 model the old frame is generated by the eight rational $I_2$ roots, nine independent sections and the 2-torsion section. The torsion class adjoins half the sum of the roots. Its inclusion gives frame determinants 440, 552, 588 and 808. The verifier rules out an index divisible by 2 using Kummer characters on good specialized fibers, and also tests 7 for X588. Those are all primes whose squares divide these determinants. A torsion section of odd order would meet all identity components, and every nonzero 2-torsion section must meet all eight nonidentity components to have height zero. Thus the saved 2-torsion accounts for the whole torsion subgroup. The lattice witnesses have root ranks respectively 4, 3, 3 and 2.

**The X8 upper bound.** Every frame for this NS lattice has rank 17 and cyclic discriminant group of order 8. Its order-2 element is isotropic, so it has an even index-2 overlattice of determinant 2. The four possible root systems of the latter are $2E_8+A_1$, $D_{16}+A_1$, $A_{17}$ and $D_{10}+E_7$. Passing to the kernel of a mod-2 character retains at least 15 independent roots in each case. On $A_n$ the character partitions the coordinates into two sets, losing at most one rank. On $D_n$ a character given by integer dual coordinates retains two $D$ blocks (an isolated coordinate can lose one rank), and half-integral coordinates retain $A_{n-1}$. On $E_7$ and $E_8$ direct enumeration of the characters gives minimum retained ranks 6 and 8. Thus $17-15=2$ is an upper bound, attained by the supplied class. [Classification of determinant-2 lattices, p. 163](https://doi.org/10.1017/S0027763000004359)

**The discriminants −27 and −163.** Schütt’s X27 has geometric Picard rank 20 over $\mathbb Q$ and discriminant −27. For the other two X27 equations the verifier constructs full-rank sublattices of absolute determinant 27 using the cube-root-of-unity action. The only possible proper enlargement has determinant 3, whose K3 fibrations all have geometric rank at most 1. The two equations have geometric ranks 4 and 2, excluding that enlargement. [Schütt, Example 23](https://arxiv.org/pdf/0804.1558#page=12) · [The six discriminant-3 fibrations](https://arxiv.org/pdf/2311.11766#page=5)

At the three exceptional X1020 and X1152 points, the height lattice generated by **all** specialized sections, together with the fiber components and $U$, gives absolute determinant 163. Its primality rules out a proper enlargement. The $I_3$ is split and the $I_2$ components and sections are rational in each case. Elkies enumerated all 167,889 frame classes in rank 18 and determinant 163. Their Mordell–Weil ranks range from 1 to 11. [Elkies, *K3 surfaces and elliptic fibrations*, slides 12 and 24](https://www.birs.ca/workshops/2018/18w5190/files/Noam_D_Elkies.pdf)

## Exact Mordell–Weil ranks of the listed fibrations

The default X27 model is the only catalogue entry whose saved sections fall short of the full rational rank. The table gives the free rank over $K(T)$, with $K=\mathbb Q$ for a fixed model and $K=\mathbb Q(C)$ for a generic family. The geometric column extends the constant field to $\overline K$ and keeps $T$ variable. Run `gp -q -s 128M verify-ranks.gp` from the repository root to reproduce the height and reduction calculations. [PARI/GP verifier](verify-ranks.gp)

| Model | Rank of saved sections | Exact rational rank | Exact geometric rank |
| --- | ---: | ---: | ---: |
| X8 family and all three saved coefficient points | 1 | 1 | 1 |
| X27 default | 1 | **2** | 4 |
| X27 CM base change | 1 | 1 | 2 |
| X27 Schütt model with 3-torsion | 1 | 1 | 1 |
| Original X440, X552, X588 and the three rank-9 X808 models | 9 | 9 | 9 |
| X440 rank-13 fibration | 13 | 13 | 13 |
| X552 rank-14 fibration | 14 | 14 | 14 |
| X588 rank-13 fibration | 13 | 13 | 13 |
| X588 rank-14 fibration | 14 | 14 | 14 |
| X588 rank-15 fibration | 15 | 15 | 15 |
| X808 rank-14 fibrations, all three sources | 14 | 14 | 14 |
| X808 rank-15 fibrations, all three sources | 15 | 15 | 15 |
| X808 rank-16 fibration, default source | 16 | 16 | 16 |
| X1008 fixed | 17 | 17 | 17 |
| X1020 family and its three saved points with $u\ne-18$ | 17 | 17 | 17 |
| X1020 at $(-18,0)$ | 11 | 11 | 11 |
| X1032 fixed, genus-2 and incidence models, and all saved coefficient points | 17 | 17 | 17 |
| X1092 family and all four saved coefficient points | 17 | 17 | 17 |
| X1152 family and the fixed models at $(4,4)$ and $(4,-7)$ | 17 | 17 | 17 |
| X1152 at $(1/4,-1)$ and $(1/4,7/4)$ | 10 | 10 | 10 |

The fixed rank-17 models also attain the absolute maximum for an elliptic K3 surface over $\mathbb Q(T)$. Over algebraically closed constants in characteristic zero, the absolute maximum is 18. [Schütt on the rational rank bound](https://arxiv.org/abs/0804.1558) · [Schütt and Shioda on geometric rank](https://arxiv.org/abs/0907.0298)

**The second X27 section.** In the coordinates of `27/QT/27.gp`, an additional section is

$$
Q=\left(\frac{3T^3+1}{4},\frac{9T^3-1}{8}\right).
$$

Together with the saved section $P$, its height matrix is $\left(\begin{smallmatrix}2/3&1\\1&3\end{smallmatrix}\right)$, of determinant 1. The two $I_0^*$ and three $IV$ fibers have total root rank 14, so Shioda–Tate bounds the geometric rank by 4. On a $j=0$ model the endomorphism $(x,y)\mapsto(\zeta_3 x,y)$ sends independent rational sections to a second set independent of the first. Indeed, subtracting the complex conjugate of a relation eliminates its rational terms and applies the nonzero isogeny $[\zeta_3-\bar\zeta_3]$ to the rest. This gives rational rank 2 and geometric rank 4. The same argument gives ranks 1 and 2 on the CM base change, whose two $II^*$ fibers have total root rank 16. The Schütt model has fibers $I_9,I_9,I_2$ and four $I_1$, so its geometric rank is at most 1. [Shioda–Tate and section heights](https://arxiv.org/abs/0907.0298)

**The Picard upper bounds.** Write $R=\sum_v(m_v-1)$, where $m_v$ is the number of geometric components of a fiber. Shioda–Tate gives $r_{\rm geom}=\rho-2-R$ and a complex K3 has $\rho\le20$. At the exceptional X1020 point the reducible fibers are five $I_2$ and one $I_3$. At each exceptional X1152 point they are six $I_2$ and one $I_3$. The specialized sections attain the resulting upper bounds 11 and 10. In both cases the Picard number is 20. [Elliptic surfaces](https://arxiv.org/abs/0907.0298)

For the Picard-number-19 entries the verifier compares two good reductions. For the rank-9 and rank-17 models it sums the elliptic fiber traces $a_t$ over $\mathbf P^1(\mathbf F_p)$, including infinity. After removing the fiber, zero section, nonidentity components and $r$ independent rational sections, the remaining trace is $b=-\sum_t a_t-rp$. Its three eigenvalues have polynomial $(X-\varepsilon p)(X^2-sX+p^2)$. The chosen primes have $|b|>p$, so $\varepsilon=\operatorname{sign}(b)$ and $s=b-\varepsilon p$. The verifier checks $p\nmid s$. Over $\mathbf F_{p^2}$ the Picard number is then 20 and Artin–Tate gives discriminant squareclass $s^2-4p^2$. Distinct squareclasses at two primes exclude characteristic-zero Picard number 20. X8 uses the repository's point counts over both finite fields. [Two-prime comparison](https://arxiv.org/abs/math/0506416) · [X8 certificates](curves/README.md#verify-the-fiber-rank-bounds-and-the-k3-discriminants)

Each generic family has a smooth coefficient specialization of geometric Picard number 19, which bounds its generic Picard number from above. The marked sections give the matching lower bound together with the trivial lattice. X8 has $I_7$ and $I_{11}$ already over the generic coefficient field. The X1032 incidence component contains the fixed rank-17 model at its distinguished point.

The three neighbor fibrations on X1152 at $(4,4)$ have exact rational and geometric ranks **17** (#4239), **17** (#3900) and **16** (#6782). The original 17 rational sections, fiber and zero section span the geometric Néron–Severi group over $\mathbb Q$, so Galois acts trivially for all three fibrations. The first two have 24 irreducible nodal fibers. The last has one $I_2$ and 22 nodal fibers. The rank-32 database records specialize the new base parameter once more. [Neighbor equations](curves/neighbors/1152-data.gp) · [Changes of fibration](curves/README.md#rank-32-on-x1152-by-changing-the-fibration)

### A rank-13 equation on X440 over $\mathbb Q(T)$

Run `read("440.13.gp")` in `440/QT/`. The equation has the form $y^2+(a_1x+a_3)y=x(x+n)(x+h)$. The first two basis sections are $(0,0)$ and $(-n,0)$. All thirteen have polynomial coordinates in $T$. [Factored equation](440/QT/440.13.surface.gp) · [Mordell–Weil basis](440/QT/440.13.sections.gp)

To recover the new base from the original equation, write $t$ for the old base and complete the square in $y$. In the order of the original saved sections, put $P=S_1-S_2-S_3-S_6+S_8$. Write $P=(X/k^2,Y/k^3)$ with $k=t^2-179t/572-225/208$, and let $c$ be the polynomial remainder of $-Y/X$ modulo $k^2$. The slope of the line through $-P$ gives the new parameter

$$
z=\frac{y+P_y}{x-P_x},\qquad
T=\frac{5}{3432}\left(\frac{kz-c}{k^2}+\frac{13093}{110}\right).
$$

At fixed $T$ the two residual intersections of the line with the old cubic give a double cover $w^2=f(t,T)$ of the $t$-line. The polynomial $f$ is quartic in $t$. Above $t=3/4$ the point with $w=-355212T^2-1182753T/2+781638$ supplies the zero section. The verifier checks both changes of coordinates and their inverses at the generic point of this quartic. [Birational maps](440/QT/440.13.pencil.gp) · [Verifier](verify-ranks.gp)

The four $I_2$ fibers lie at $T=0,12,13/14,\infty$. The remaining sixteen geometric singular fibers are $I_1$. This gives eight roots of type $4A_1$. The earlier lattice certificate finds a distinct rank-13 fibration with ten roots. [Lattice certificate](verify-fibrations.gp)

Shioda–Tate gives geometric rank $19-2-4=13$. The thirteen rational sections have height determinant $55/2$. A nonzero torsion section would need local height corrections totaling at least $4$, whereas the four $I_2$ fibers contribute at most $2$. With trivial torsion, the section lattice and fiber components give absolute determinant $2^4(55/2)=440=|\operatorname{disc}\mathrm{NS}|$. Thus the displayed sections form a full basis over both $\mathbb Q(T)$ and $\overline{\mathbb Q}(T)$.

### Further explicit changes of fibration over $\mathbb Q(T)$

Each equation has the form $y^2+(a_1x+a_3)y=x(x+n)(x+h)$. Load its GP file from the corresponding `QT/` directory and call `sections()` for a full basis. The pencil parameters give a signed sum of the original sections and the rational change of variables to the new equation. The verifier checks these maps in both directions on the common quartic. [Quartic maps](two-neighbor.gp) · [Verifier](verify-ranks.gp)

| Surface | Equation and sections | $I_2$ fibers | $I_1$ fibers | Height determinant |
| --- | --- | --- | ---: | ---: |
| X552 | [Equation](552/QT/552.14.surface.gp) · [Basis](552/QT/552.14.sections.gp) · [Pencil](552/QT/552.14.pencil.gp) | $0,26,\infty$ | 18 | $69$ |
| X588, rank 13 | [Equation](588/QT/588.13.surface.gp) · [Basis](588/QT/588.13.sections.gp) · [Pencil](588/QT/588.13.pencil.gp) | $0,4,1/5,\infty$ | 16 | $147/4$ |
| X588, rank 14 | [Equation](588/QT/588.14.surface.gp) · [Basis](588/QT/588.14.sections.gp) · [Pencil](588/QT/588.14.pencil.gp) | $0,-14,\infty$ | 18 | $147/2$ |
| X588, rank 15 | [Equation](588/QT/588.15.surface.gp) · [Basis](588/QT/588.15.sections.gp) · [Pencil](588/QT/588.15.pencil.gp) | $0,\infty$ | 20 | $147$ |
| X808 default, rank 14 | [Equation](808/QT/808.14.surface.gp) · [Basis](808/QT/808.14.sections.gp) · [Pencil](808/QT/808.14.pencil.gp) | $0,8/19,\infty$ | 18 | $101$ |
| X808 default, rank 15 | [Equation](808/QT/808.15.surface.gp) · [Basis](808/QT/808.15.sections.gp) · [Pencil](808/QT/808.15.pencil.gp) | $0,\infty$ | 20 | $202$ |
| X808 default, rank 16 | [Equation](808/QT/808.16.surface.gp) · [Basis](808/QT/808.16.sections.gp) · [Pencil](808/QT/808.16.pencil.gp) | $\infty$ | 22 | $404$ |
| X808 model 01, rank 14 | [Equation](808/QT/808.14-model-01.surface.gp) · [Basis](808/QT/808.14-model-01.sections.gp) · [Pencil](808/QT/808.14-model-01.pencil.gp) | $0,42/29,\infty$ | 18 | $101$ |
| X808 model 01, rank 15 | [Equation](808/QT/808.15-model-01.surface.gp) · [Basis](808/QT/808.15-model-01.sections.gp) · [Pencil](808/QT/808.15-model-01.pencil.gp) | $0,\infty$ | 20 | $202$ |
| X808 model 02, rank 14 | [Equation](808/QT/808.14-model-02.surface.gp) · [Basis](808/QT/808.14-model-02.sections.gp) · [Pencil](808/QT/808.14-model-02.pencil.gp) | $0,67/32,\infty$ | 18 | $101$ |
| X808 model 02, rank 15 | [Equation](808/QT/808.15-model-02.surface.gp) · [Basis](808/QT/808.15-model-02.sections.gp) · [Pencil](808/QT/808.15-model-02.pencil.gp) | $0,\infty$ | 20 | $202$ |

On X588, the first change of fibration goes from the original model to rank 13. Two different pencils on that rank-13 model give ranks 14 and 15. On X808, each of the three original equations has its own rank-14 intermediate model and a rank-15 pencil on that model. The default rank-14 model also gives rank 16. Each pencil file names its immediate source and uses that source’s section order.

For each row, the $R$ fibers of type $I_2$ account for all reducible fibers. Shioda–Tate gives rank $19-2-R$. The local height corrections total at most $R/2<4$, so torsion is trivial. Multiplying the displayed height determinant by $2^R$ recovers the full NS discriminant, proving that the rational sections have index one.

## The 1152 family over Q(C)(T)

The equation is $y^2=x^3+A(T,u,v)x+B(T,u,v)$. The functions `A_coefficients(u,v)` and `B_coefficients(u,v)` give the exact coefficients in descending powers of $T$, from degree 8 and 12 respectively down to the constant term. Each entry is a rational function on the affine curve $C$ given by

$$
-v^4+2(1-u)v^3+(u+1)^2v^2+2(u-1)(u^2+1)v-2u(u^2+u+1)=0.
$$

Start `gp -s 64M` in `1152/QCT/`. Picking a saved point on $C$ specializes the equation and its 17 ordered sections while leaving $T$ free.

```gp
read("1152.gp");

P = parameter_points[1];            \\ [4, 4]
parameter_relation(P[1], P[2])      \\ 0

pA = A('T, P[1], P[2]);
pB = B('T, P[1], P[2]);
[poldegree(pA), poldegree(pB)]       \\ [8, 12]
E = ellinit([0, 0, 0, pA, pB]);     \\ equivalently ellinit(surface('T, P[1], P[2]))
S = sections('T, P[1], P[2]);       \\ all sections on that surface

print([#S, vecmin(vector(#S, i, ellisoncurve(E, S[i])))])
\\ [17, 1]

h(Q) = if(#Q == 1, 0, max(poldegree(numerator(Q[1])), 4 + poldegree(denominator(Q[1]))));
G = matrix(#S, #S, i, j, (h(S[i]) + h(S[j]) - h(ellsub(E, S[i], S[j]))) / 2);
[matrank(G), matdet(G)]
\\ [17, 1152]
```

To work over the full function field, start a fresh GP session in the same directory. Give $T$ highest variable priority and form the quartic extension of $\mathbb Q(u)$ generated by $v$.

```gp
'T; 'v; 'u;
read("1152.gp");
vC = Mod('v, parameter_relation('u, 'v));
w = surface('T, 'u, vC);
S = sections('T, 'u, vC);
P = S[1];
P[2]^2 == P[1]^3 + w[4]*P[1] + w[5]  \\ 1
```

The fixed models in `1152/QT/` record `parent_model` and `coefficient_point` for $(4,4)$ and $(4,-7)$. After loading either model, use `A('T)`, `B('T)`, and `sections('T)` directly. At both points the discriminant is squarefree of degree 24 in $T$, so the K3 fibration has 24 nodal fibers and is smooth over $T=\infty$. Three database curves use the $(4,4)$ model through a change of fibration. [Curve records and parameters](curves/README.md#rank-32-on-x1152-by-changing-the-fibration)

## Check the section lattice for discriminant 1008

```gp
read("1008.gp");

E = ellinit(surface('T));
S = sections('T);

print([#S, vecmin(vector(#S, i, ellisoncurve(E, S[i])))])
\\ [17, 1]

h(Q) = if(#Q == 1, 0, max(poldegree(numerator(Q[1])), 4 + poldegree(denominator(Q[1]))));
G = matrix(#S, #S, i, j, (h(S[i]) + h(S[j]) - h(ellsub(E, S[i], S[j]))) / 2);
[matrank(G), matdet(G)]
\\ [17, 1008]
```
