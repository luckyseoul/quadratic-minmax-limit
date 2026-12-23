# Unreviewed contact-floor estimates

23 December 2026. Codex `gpt-6.3-astra`, effort `ultra`, CLI 0.179.0,
session `01a2a05e-f9c6-7393-9be0-4141f24db505`. Verdict UNCERTAIN,
confidence 0.95. This note copies that answer. It is not a reviewed
proof. The original MO limit is OPEN. Nothing here was entered in
`src/original_mo_status.py`.

The model did not prove \(H=L\) or \(H>L\). It stated a lower-tail
bound for budget coordinates of an order-minimizing signing, and said
the comparison at intermediate cap heights remains unresolved.

## Claimed simultaneous bound

Fix \(n\ge 3\), \(0<t<1\), \(p=2/(1-t)\), and a minimizing signing \(A\)
for \(F_t\). Write \(D=2F_t(A)\), \(D_0=2F_0(A)\), \(\pi_i=d_i/D\),
\(R_i=|X_i|^p\), and \(\rho_i=\inf R_i\) on the contact support. The
claimed inequality is
\[
\sum_i\pi_i(1-\rho_i^t)
\le
\frac{2(n-1)\bigl((p-1)D+D_0-2n\sqrt{n-1}\bigr)}{(n-2)(p-1)D}.
\]
The stated route is a contact multiplier inequality, positive
semidefiniteness of \((p-1)\operatorname{diag}(d_j R_j^t)-sA\) on each
contact, and two test vectors built from \(e_i\) and \(Ae_i\).

## Claimed behavior near the quadratic endpoint

Let \(G\) be standard normal and \(g_p=2^t(\mathbb E|G|^p)^{2/p}\).
The answer claims \(D_0\le g_p D\) for every signing, and therefore
\[
\limsup_n\sum_i\pi_i(1-\rho_i^t)
\le
\frac{2(p-2+g_p-1)}{p-1}=O(t)
\]
as \(t\downarrow 0\), for a minimizing signing. For \(0<h<1\) and
\(0<t\le 1/2\) it claims
\(\limsup_n\pi\{\rho_i\le h\}=O(t)/(1-h^t)\).

## Claimed power bound

For every \(n\ge 3\) and \(0<h<1\),
\[
\pi\{\rho_i\le h\}
\le
9p^3(p-1)\Bigl(\frac{n}{n-1}\Bigr)^2 h^t.
\]
The stated route uses the contact Hessian on \(\operatorname{span}\{e_i,Ae_i\}\),
then replaces the edges that touch the small-floor set by a principal
submatrix of a Sylvester signing of operator norm at most \(\sqrt{2n}\).

## Claimed consequence

Writing \(\ell=\log(1/b)\), the answer claims
\[
\limsup_{\min(n,m)\to\infty}
\int_0^1\int_0^b [S_n-S_m]_+\,\frac{dh}{h}\,dt
=
O\Bigl(\frac{b(\log\ell)^2}{\ell^2}\Bigr)
\]
as \(b\downarrow 0\). It says this controls only the small-cap
contribution, independently of the ordering of \(f_n\) and \(f_m\).
The comparison on compact intervals of cap heights is the remaining
question. Inequality (8) of the contact-spread draft stays unproved.
