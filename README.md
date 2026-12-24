# MITTP_UQ · pure Matérn, variance applied once

Codes for performing CFD-UQ. 

Check the docs:  [MITTP-UQ documentation](docs/index.md)


# Formulation

Same framework as `MITTP_UQ_2_pure_matern`, with the variance applied once. The kernel carries `s_2` and the log-normal transform does not scale the field again. Only the transform differs, in `driver/src/grf_remote.py` and `driver/src/grf_remote_tr.py`.

```python
        C = self.s_2 / g * u * scipy.special.k1(u)   # u = sqrt(2) * r / l, unchanged
        np.fill_diagonal(C, self.s_2 / g)            # unchanged
        phi = np.exp(rf)                             # MITTP_UQ_2_pure_matern: np.exp(np.sqrt(self.s_2) * rf)
```

$$
\boxed{\phi=\exp(g),\qquad g\sim\mathcal{GP}(0,\,C),\qquad C(0)=\sigma^2=\texttt{s\_2}}
$$

With $\nu = 1$ ($\Gamma(1) = 1$):

$$C(r)=\sigma^2\,\sqrt2\,\frac{r}{\ell}\,K_1\!\left(\sqrt2\,\frac{r}{\ell}\right),\qquad \ell=\frac{k_{l0}\,\overline{\mathrm{ILS}}}{2}$$

"Unit variance" in the folder name means that no second variance factor is applied to the field. The kernel variance is $\sigma^2$, not 1.

## Relation to the other versions

All modes kept, before negative eigenvalues are clipped:

| Framework | $C(0)$ | Transform | $\mathrm{Var}[\ln\phi]$ | `s_2` = 1.24 |
|---|---|---|---|---|
| `MITTP_UQ` | $\sqrt2\,\sigma^2$ | $\exp(\sigma g)$ | $\sqrt2\,\sigma^4$ | 2.175 |
| `MITTP_UQ_2_pure_matern` | $\sigma^2$ | $\exp(\sigma g)$ | $\sigma^4$ | 1.538 |
| `MITTP_UQ_3_pure_matern_unitVariance` | $\sigma^2$ | $\exp(g)$ | $\sigma^2$ | 1.24 |

- The covariance, eigenvalues and eigenvectors are identical to `MITTP_UQ_2_pure_matern`. For the same $\xi$, $\ln\phi$ is divided by $\sigma$.
- Truncating the modes lowers $\mathrm{Var}[\ln\phi]$ below $\sigma^2$.
- With `cov_form: mean`, the matrix can have negative eigenvalues when the ILS varies sharply. They are clipped to zero. Check `D_raw.csv`.
