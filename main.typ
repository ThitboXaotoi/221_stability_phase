#set page(margin: 1in)
#set text(size: 11pt, font: "New Computer Modern")
// captions in italic, with "Figure n" in bold italic
#show figure.caption: it => emph[
  #strong[#it.supplement #context it.counter.display(it.numbering)]#it.separator#it.body
]

#align(center)[
  #text(size: 16pt, weight: "bold")[Math 221: Stability Solution and Diagram] \
  #v(0.3em)
]

#v(1em)

#block(inset: (x: 2em))[
  *Abstract.* We study the stability of the fixed points of $x'' + b x' - k x + x^3 = 0$ for real $b$ and $k$, and plot the stability diagram in the $(b, k)$-plane. We linearize the system at each fixed point and use the eigenvalues of the resulting matrix. On the lines $b = 0$ and $k = 0$, the eigenvalues do not decide the stability, so we compute the phase portraits numerically in GNU Octave and read the stability from them. For $b < 0$, every fixed point is unstable. For $b > 0$, the origin is asymptotically stable when $k <= 0$, and when $k > 0$ the origin is a saddle while the two fixed points $(plus.minus sqrt(k), 0)$ are asymptotically stable. On $b = 0$, the stable fixed points are centers: stable, but not asymptotically stable.
]

#v(0.5em)

= Discussion

Consider the Nonlinear Differential Equation:
$
x'' + b x' - k x + x^3 = 0
$

== 1. Method

- We study the stability in two steps. First, we linearize the system at each fixed point and use the eigenvalues of the resulting matrix. Second, for the cases the eigenvalues do not decide, we compute the phase portraits numerically and read the stability from them.
- *Tools.* All computations use GNU Octave [2].
  + *Fixed points:* solve $x' = 0$, $v' = 0$ with `fsolve`, starting from a $9 times 9$ grid of points.
  + *Phase portraits:* trajectories with `ode45` [3], plotted with the vector field and the eigenvector directions.

== 2. Linearization

- As the equation is a nonlinear differential equation, we want to rebuild the equation as a 2D autonomous system. So, we linearize this equation to study the eigenvalues of the resulting matrix. Let $v = x'$. The original equation becomes the 2D autonomous system
$
  x' = v, quad v' = k x - b v - x^3.
$

- *Fixed points.* A fixed point satisfies $v = 0$ and $k x - x^3 = 0$. Hence the origin $(0, 0)$ is always a fixed point, and for $k > 0$ there are two more, $(plus.minus sqrt(k), 0)$.

- *Linearized system.* Let $(a, 0)$ be a fixed point, and write $x = a + u$. Then $u' = x' = v$. Expanding the cubic term,
$
  x^3 = (a + u)^3 = a^3 + 3a^2 u + 3a u^2 + u^3.
$
Since $k a - a^3 = 0$ at a fixed point, substituting into the system gives
$
  u' = v, quad v' = (k - 3a^2) u - b v - 3a u^2 - u^3.
$
Near the fixed point, $u$ is small, so we can neglect the $u^2$ and $u^3$ terms.
Keeping only the terms linear in $u$ and $v$, we obtain the linear system
$
  mat(u; v)' = A mat(u; v),
  quad A = mat(0, 1; k - 3a^2, -b),
$
with
$
  op("Tr") A = -b, quad det A = 3a^2 - k.
$ 
== 3. Eigenvalues and stability

- The *eigenvalues* of $A$ are

$
  lambda = frac(-b plus.minus sqrt(b^2 - 4(3a^2 - k)), 2).
$

- *Stability from the eigenvalues*
By the Hartman–Grobman theorem [1, Lecture 20], the eigenvalues of the linearized system determine the stability of the fixed point of the nonlinear system. If both eigenvalues have negative real parts, the fixed point is asymptotically stable. If at least one eigenvalue has a positive real part, the fixed point is unstable. Otherwise, the eigenvalues do not decide.\
*Case 1*. At origin, $a = 0$,\
Therefore, 
$
  lambda = frac(-b plus.minus sqrt(b^2 + 4k), 2).
$

For $k>0$, $det A < 0$, so the eigenvalues are real with opposite signs. The origin is a saddle point, which is unstable $forall b$

For $k<0$, $det A > 0$, so the eigenvalues have real parts with the sign of $op("Tr")A = -b$. The origin is asymptotically stable for $b > 0$ and unstable for $b < 0$. It is a node when $b^2 > -4k$ and a spiral when $b^2 < -4k$.

*Case 2*. Outer pair ($a = plus.minus sqrt(k)$, $k>0$)

Here, $det A = 3 k - k = 2k$, and
$
lambda = frac(-b plus.minus sqrt(b^2 - 8k), 2)
$

The outer pair is asymptotically stable for \ $b > 0$ and unstable for $b>0$ and unstable for $b<0$. Each is a node when $b^2 > 8k$ and a spiral when $b^2 < 8k$ 

*Case 3*. Eigenvalues do not decide ($b=0$ or $k=0$)

At $b=0$, the eigenvalues at the origin ($k<0$) is imaginary with real part at zero.

At $k=0$, the only fixed point is at the origin, with $lambda=0$ or $lambda=-b$. For $b<0$, the eigenvalue $-b$ is positive, so the origin is unstable. For $b>=0$, the eigenvalues do not decide.

#figure(
  image("output/fig_linearization.png", width: 100%),
  placement: auto,
  caption: [Phase portraits where the eigenvalues decide the stability.],
)

#figure(
  image("output/fig_simulation.png", width: 75%),
  placement: auto,
  caption: [Phase portraits where the eigenvalues do not decide the stability.],
)

== 4. Observations

- *Cases the eigenvalues decide.* The phase portraits in Figure 1 agree with the linearization in Section 3. For $b < 0$, the trajectories move away from every fixed point, and for $b > 0$ they approach the stable fixed points. Near the saddle, trajectories arrive along the stable eigenvector and leave along the unstable one. Near a node, they enter or leave tangent to the slow eigenvector.
- *Cases the eigenvalues do not decide.* For these, we read the stability from Figure 2.
- *$b = 0$.* In Figure 2, the trajectories around the origin ($k <= 0$) and around the outer pair ($k > 0$) are closed curves, so these fixed points are centers. A trajectory that starts close stays close, but it keeps circling and does not approach the fixed point. So they are stable but not asymptotically stable. The origin for $k > 0$ is still a saddle.
- *$b = 0$, $k = 0$.* Both eigenvalues are $0$. The closed curves are still there, but they are flat near the $x$-axis, since only the $x^3$ term pulls the trajectory back. The origin is stable but not asymptotically stable.
- *$k = 0$, $b > 0$.* One eigenvalue is $0$. All trajectories approach the origin, so it is asymptotically stable. They come in along the $x$-axis, the eigenvector of $lambda = 0$, and slowly, since along this direction only the $x^3$ term acts.
- These conclusions come from numerical computation, not from a proof. Linearization cannot tell a center from a spiral in a nonlinear system, which is why these cases need the phase portraits.

== 5. Stability diagram

#let bk-diagram = {
  // window: b in [-3, 3], k in [-1.5, 1.5]
  let W = 400pt
  let H = 235pt
  let bmax = 3
  let kmax = 1.5
  let X(b) = (b + bmax) / (2 * bmax) * W
  let Y(k) = (kmax - k) / (2 * kmax) * H
  let lbl(b, k, w: 130pt, body) = place(top + left, dx: X(b) - w / 2, dy: Y(k) - 0.55em,
    box(width: w, align(center, text(size: 8pt, body))))
  let poly(f, b0, b1, n: 60) = {
    let pts = range(n + 1).map(i => { let b = b0 + (b1 - b0) * i / n; (X(b), Y(f(b))) })
    curve(stroke: (paint: black, thickness: 0.8pt, dash: "dashed"),
      curve.move(pts.first()), ..pts.slice(1).map(p => curve.line(p)))
  }
  let red = rgb("#c0392b")
  let green = rgb("#1e8449")
  let blue = rgb("#1f4e9c")
  let sw(c) = box(baseline: -0.3em, line(length: 16pt, stroke: 2pt + c))
  let key = text(size: 8pt, grid(
    columns: (auto, auto), column-gutter: 6pt, row-gutter: 5pt, align: left + horizon,
    grid.cell(colspan: 2)[*On the axes* (from the phase portraits, Section 4):],
    sw(blue), [$b = 0$: saddle + centers ($k > 0$); stable, not asymptotically stable ($k = 0$); center ($k < 0$)],
    sw(green), [$k = 0$, $b > 0$: asymptotically stable (slow approach along the $x$-axis)],
    sw(red), [$k = 0$, $b < 0$: unstable],
  ))
  stack(dir: ttb, spacing: 10pt, box(width: W, height: H, {
    // regions
    place(top + left, rect(width: W / 2, height: H / 2, stroke: none, fill: rgb("#f6d5d1")))
    place(top + left, dx: W / 2, rect(width: W / 2, height: H / 2, stroke: none, fill: rgb("#d3ead6")))
    place(top + left, dy: H / 2, rect(width: W / 2, height: H / 2, stroke: none, fill: rgb("#fbeae8")))
    place(top + left, dx: W / 2, dy: H / 2, rect(width: W / 2, height: H / 2, stroke: none, fill: rgb("#ebf6ec")))
    place(top + left, rect(width: W, height: H, stroke: 0.5pt + gray, fill: none))
    // node / spiral boundaries
    place(top + left, poly(b => b * b / 8, -bmax, bmax))
    place(top + left, poly(b => -b * b / 4, -calc.sqrt(6), calc.sqrt(6)))
    // axes, colored by stability on them
    place(top + left, line(start: (0pt, Y(0)), end: (X(0), Y(0)), stroke: 2pt + red))
    place(top + left, line(start: (X(0), Y(0)), end: (W, Y(0)), stroke: 2pt + green))
    place(top + left, line(start: (X(0), 0pt), end: (X(0), H), stroke: 2pt + blue))
    place(top + left, dx: X(0) - 3pt, dy: Y(0) - 3pt, circle(radius: 3pt, fill: blue))
    place(top + left, dx: W + 4pt, dy: Y(0) - 0.5em, $b$)
    place(top + left, dx: X(0) - 3pt, dy: -1.3em, $k$)
    // region labels
    lbl(-1.6, 1.3)[origin: saddle \ outer pair: unstable]
    lbl(1.6, 1.3)[origin: saddle \ outer pair: asympt. stable]
    lbl(-1.3, -1.25)[origin: unstable]
    lbl(1.3, -1.25)[origin: asympt. stable]
    // node / spiral labels
    lbl(-1.1, 0.62, w: 60pt)[_spiral_]
    lbl(1.1, 0.62, w: 60pt)[_spiral_]
    lbl(-2.55, 0.3, w: 60pt)[_node_]
    lbl(2.55, 0.3, w: 60pt)[_node_]
    lbl(-0.6, -0.55, w: 60pt)[_spiral_]
    lbl(0.6, -0.55, w: 60pt)[_spiral_]
    lbl(-2.55, -0.35, w: 60pt)[_node_]
    lbl(2.55, -0.35, w: 60pt)[_node_]
    lbl(2.25, 1.0, w: 60pt)[$k = b^2 slash 8$]
    lbl(-2.6, -1.0, w: 70pt)[$k = -b^2 slash 4$]
    // axis labels
    lbl(-1.6, 0.1, w: 110pt)[#text(fill: red)[unstable]]
    lbl(1.6, 0.1, w: 110pt)[#text(fill: green)[asympt. stable]]
    lbl(0.78, 1.38, w: 80pt)[#text(fill: blue)[saddle + centers]]
    lbl(0.55, -1.38, w: 60pt)[#text(fill: blue)[center]]
  }), key)
}

- Combining Sections 3 and 4, Figure 3 shows the stability in the $(b, k)$-plane.
- *Regions.* For $b < 0$, every fixed point is unstable. For $b > 0$, the origin is asymptotically stable when $k < 0$. When $k > 0$, the origin is a saddle and the outer pair $(plus.minus sqrt(k), 0)$ is asymptotically stable.
- *On the axes.* From the observations in Section 4, on $b = 0$ the stable fixed points are centers: stable, but not asymptotically stable (for $k > 0$ the origin is still a saddle). On $k = 0$, the origin is asymptotically stable for $b > 0$ and unstable for $b < 0$.
- The dashed curves $k = b^2 slash 8$ and $k = -b^2 slash 4$ separate nodes from spirals. They do not change the stability.

#figure(
  bk-diagram,
  caption: [Stability diagram in the $(b, k)$-plane. Regions from the linearization (Section 3); colored axes from the phase portraits (Section 4). Dashed: boundary between nodes and spirals.],
)

= Supplemental Data

The Octave code (`stability_compute.m` for the computation, `stability_plot.m` for Figures 1 and 2), the computed results (`stability_results.txt`), and the Typst source of this report are available at #link("https://github.com/ThitboXaotoi/221_stability_phase").

= References

[1] MATH 221 lecture notes, Fall 2026: Lecture 18, _Stability of linear systems_; Lecture 19, _Autonomous systems and their stability_; Lecture 20, _Stability of nonlinear systems_ (hyperbolic fixed points and the Hartman–Grobman theorem).

[2] J. W. Eaton, D. Bateman, S. Hauberg, R. Wehbring, _GNU Octave version 11.3.0 manual: a high-level interactive language for numerical computations_, https://octave.org.

[3] J. R. Dormand, P. J. Prince, "A family of embedded Runge–Kutta formulae," _Journal of Computational and Applied Mathematics_ 6(1), 19–26, 1980.


