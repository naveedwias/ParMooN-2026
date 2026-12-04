R=[
# 1 regularity sentence
(r'''As in \cite{AAJ27}, we assume that $(\tu,\tp)\in\tilde{\bV}\times\tilde Q$.
This holds on convex domains with $\Gamma_D=\partial\Omega$ (in $d=2$, and in $d=3$ for convex polyhedra),
since $\bF^{n+1}\in\bm L^2(\Omega)$ and $(\tu\cdot\nabla)\tu\in\bm L^{3/2}$ is improved to $\bm L^2$ by a bootstrap argument.''',
r'''As in \cite{AAJ27}, we assume that $(\tu,\tp)\in\tilde{\bV}\times\tilde Q$.
This holds on convex domains with $\Gamma_D=\partial\Omega$, in $d=2$ and for convex polyhedra in $d=3$.
Indeed, $\bF^{n+1}\in\bm L^2(\Omega)$, and a bootstrap argument improves $(\tu\cdot\nabla)\tu\in\bm L^{3/2}$ to $\bm L^2$.'''),
# 2 lemma exact statement
(r'''$\bud^{n+1}$ be given by \eqref{eq:udot}. Then $(\bU^{n+1},P^{n+1})$ is the
SUPG/PSPG/grad-div solution of the auxiliary steady Navier--Stokes problem \eqref{eq:aux}, with
the convection field and the SUPG/PSPG test function evaluated at the discrete solution itself (the
converged Picard iterate), i.e.,''',
r'''$\bud^{n+1}$ be given by \eqref{eq:udot}. Then $(\bU^{n+1},P^{n+1})$ is the
SUPG/PSPG/grad-div solution of the auxiliary steady Navier--Stokes problem \eqref{eq:aux}. The
convection field and the SUPG/PSPG test function are evaluated at the discrete solution itself, i.e.,
at the converged Picard iterate, and'''),
# 3 after lemma: applies to BE + split sentence
(r'''Exactly as in \cite[Eq.~(7)]{FGJN14}, the estimator below is an estimator for
the second part, $(\be_{\bu},e_p)$, which is the error of a stabilized
discretization of a steady Navier--Stokes problem. The first part is discussed in
Section~\ref{sec:neglected}.''',
r'''As in \cite[Eq.~(7)]{FGJN14}, the estimator below estimates the second part, $(\be_{\bu},e_p)$.
This is the error of a stabilized discretization of a steady Navier--Stokes problem. The first part is discussed in
Section~\ref{sec:neglected}. The analysis below uses only \eqref{eq:disc-aux}. So it applies after trapezoidal steps
and after backward Euler steps, and we refer to \eqref{eq:TR} for both.'''),
# 4 remark sigma grammar
(r'''Eq.~\eqref{eq:udot} suggests to move $\frac{2}{\dt_n}\bU^{n+1}$ to the
operator and to consider the auxiliary problem with a reaction term with
$\sigma=2/\dt_n$ and data $\bf^{n+1}+\frac{2}{\dt_n}\bU^n+\bud^n$.''',
r'''Eq.~\eqref{eq:udot} suggests moving $\frac{2}{\dt_n}\bU^{n+1}$ to the
operator. The auxiliary problem then has a reaction term with
$\sigma=2/\dt_n$ and the data $\bf^{n+1}+\frac{2}{\dt_n}\bU^n+\bud^n$.'''),
# 6 residual sentence
(r'''The residual \eqref{eq:rK} is the steady Navier--Stokes residual (40) of
\cite{AAJ27} with the discrete time derivative added, in the
same way as the residual (9) of \cite{FGJN14} contains $\partial_tu_h$.''',
r'''The residual \eqref{eq:rK} is the steady Navier--Stokes residual (40) of
\cite{AAJ27} with the discrete time derivative added. In the
same way, the residual (9) of \cite{FGJN14} contains $\partial_tu_h$.'''),
# 7 identity sentence
(r'''The identity \eqref{eq:GO}, the weak form of
the Oseen problem with datum $\bm G$ of the proof of Lemma~\ref{lem:exact}, and integration by parts give
the identity (20) of \cite{AAJ27}
with $\sigma=0$ and the additional term $-\Psi$. For all''',
r'''We combine \eqref{eq:GO} with the weak form of
the Oseen problem with datum $\bm G$ from the proof of Lemma~\ref{lem:exact} and integrate by parts. This gives
the identity (20) of \cite{AAJ27}
with $\sigma=0$ and the additional term $-\Psi$. For all'''),
# 8 asymptotic comparison
(r'''The asymptotic comparison of both sides of (H1)--(H4) is
therefore formal for higher order pairs, in the same way as in
\cite{FGJN14}, where the right-hand side $f-\partial_tu_h$ has the same
regularity.''',
r'''The asymptotic comparison of both sides of (H1)--(H4) is
therefore formal for higher order pairs. The same holds in
\cite{FGJN14}, where the right-hand side $f-\partial_tu_h$ has the same
regularity.'''),
# 9 H0 orders
(r'''So, in the convection-dominated regime, the left-hand side of (H0) is
formally of order $h^{k-d/2}\cdot h^{2r}$ against $h^{2r}$ on the
right-hand side, where $r=k+\frac12$ for equal order pairs and $r=k$ for inf-sup stable pairs
(Remark~1 of \cite{AAJ27}).''',
r'''In the convection-dominated regime, the left-hand side of (H0) is therefore
formally of order $h^{k-d/2}\cdot h^{2r}$, against $h^{2r}$ on the
right-hand side. Here $r=k+\frac12$ for equal order pairs and $r=k$ for inf-sup stable pairs
(Remark~1 of \cite{AAJ27}).'''),
# 10 divfree remark
(r'''Hypothesis (H0) is void if the convection field in \eqref{eq:TR} (in the
convective term and in the SUPG/PSPG test function) is replaced by a
divergence-free reconstruction $\bb^{n+1}=\Pi_{\mathrm{div}}\bU^{n+1}$, for
instance the $\bm L^2$ projection onto the divergence-free subspace of a
Raviart--Thomas space of the same order.''',
r'''Hypothesis (H0) is void if the convection field in \eqref{eq:TR} is replaced by a
divergence-free reconstruction $\bb^{n+1}=\Pi_{\mathrm{div}}\bU^{n+1}$, both in the
convective term and in the SUPG/PSPG test function. An example is the $\bm L^2$ projection onto the divergence-free subspace of a
Raviart--Thomas space of the same order.'''),
# 12 FGJN result
(r'''The result holds for the spatially semidiscrete problem with
$P_1$ elements on a uniform mesh, $\delta=h/2$, $\varepsilon\ll h$, a time-independent convection, and
initial data $u_h(0)=\Pi_hu_0$, the SUPG projection, which gives $e_h(0)=0$ in \cite[Lemma~2]{FGJN14}.''',
r'''The result holds for the spatially semidiscrete problem with
$P_1$ elements on a uniform mesh, $\delta=h/2$, $\varepsilon\ll h$, and a time-independent convection. The
initial data are $u_h(0)=\Pi_hu_0$, the SUPG projection, which gives $e_h(0)=0$ in \cite[Lemma~2]{FGJN14}.'''),
# 13 small data
(r'''So, under the same small-data condition as Theorem~\ref{thm:upper}, the velocity part of $\bd$ is controlled by the error of the
discrete time derivative alone, but with the non-robust factor $\nu^{-1/2}$.''',
r'''Under the same small-data condition as Theorem~\ref{thm:upper}, the velocity part of $\bd$ is thus controlled by the error of the
discrete time derivative alone. The factor $\nu^{-1/2}$, however, is not robust.'''),
# 14 robust bound
(r'''A robust bound of $\bd$ through \eqref{eq:d-eq} in the norm
\eqref{eq:norm} is not available, since the stability of the continuous linearized
problem in a $\nu$-uniform way holds only in norms that contain a dual norm of
the convective derivative, see \cite{Verf05}.''',
r'''A robust bound of $\bd$ through \eqref{eq:d-eq} in the norm
\eqref{eq:norm} is not available. The continuous linearized
problem is stable uniformly in $\nu$ only in norms that contain a dual norm of
the convective derivative, see \cite{Verf05}.'''),
# 15 evolutionary Oseen
(r'''If the nonlinear term in
\eqref{eq:nse} is replaced by $(\bb\cdot\nabla)\bu$ with a given
divergence-free $\bb$, i.e., for the evolutionary Oseen problem, the auxiliary problem becomes the
Oseen problem with field $\bb$, and $\Psi$ and (H6) disappear. Then (H0) becomes void, (A1) becomes the
condition $\bb\cdot\bn\ge0$ on $\Gamma_N$ on the given field (void if $\Gamma_N=\emptyset$),
and the situation is the one of \cite{FGJN14}.''',
r'''For the evolutionary Oseen problem, the nonlinear term in
\eqref{eq:nse} is replaced by $(\bb\cdot\nabla)\bu$ with a given
divergence-free $\bb$. The auxiliary problem is then the
Oseen problem with field $\bb$, and $\Psi$ and (H6) disappear. Moreover, (H0) becomes void, and (A1) reduces to the
condition $\bb\cdot\bn\ge0$ on $\Gamma_N$ (void if $\Gamma_N=\emptyset$).
This is the situation of \cite{FGJN14}.'''),
]
