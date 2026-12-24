# MITTP_UQ · Paciorek–Schervish Matérn, variance applied once

Codes for performing CFD-UQ. 

Check the docs:  [MITTP-UQ documentation](docs/index.md)


# Formulation

Same framework as `MITTP_UQ_3_pure_matern_unitVariance`, with the Paciorek–Schervish covariance in place of the arithmetic-mean length scale. The change is in `driver/src/grf_remote.py` and `driver/src/grf_remote_tr.py`.

```python
        L_ij = np.sqrt((L_i**2 + L_j**2) / 2)              # MITTP_UQ_3: (L_i + L_j) / 2
        pre  = (L_i * L_j / L_ij**2)**1.5                  # MITTP_UQ_3: 1
        C    = pre * self.s_2 / g * u * scipy.special.k1(u)   # u = 2 * sqrt(2) * r / L_ij
        np.fill_diagonal(C, self.s_2 / g)                  # unchanged
        phi  = np.exp(rf)                                  # unchanged
```

$$
\boxed{\phi=\exp(g),\qquad g\sim\mathcal{GP}(0,\,C),\qquad C_{ij}=\sigma^2\left(\frac{L_iL_j}{L_{ij}^2}\right)^{3/2}u_{ij}\,K_1(u_{ij})}
$$

$$u_{ij}=\frac{2\sqrt2\,r_{ij}}{L_{ij}},\qquad L_{ij}^2=\frac{L_i^2+L_j^2}{2},\qquad L_i=k_{l0}\,\mathrm{ILS}_i,\qquad C_{ii}=\sigma^2=\texttt{s\_2}$$

This is the Matérn kernel with $\nu=1$ in $d=3$ dimensions. The local Matérn length is $\ell_i=L_i/2$.

## Relation to MITTP_UQ_3_pure_matern_unitVariance

- The covariance is positive semi-definite for any ILS field. Only round-off can give negative eigenvalues. Check `D_raw.csv`.
- The two are equal where the ILS is uniform.
- The prefactor is at most 1. It lowers the correlation between points whose ILS differs strongly, such as near-wall and core points.
- The eigenvectors differ, so $\xi_k$ multiplies a different mode.
- With all modes kept, $\mathrm{Var}[\ln\phi]=\sigma^2$ exactly, because no negative eigenvalues are clipped. Truncation lowers it.

## Settings

- `cov_form` defaults to `paciorek`. `mean` raises an error.
- `ils_norm` is off by default, as in `MITTP_UQ_3_pure_matern_unitVariance`. When set, it normalizes $L_i$ and caps it at the domain extent. See the [driver documentation](docs/api/driver.md).
