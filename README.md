# MITTP_UQ · pure Matérn

Codes for performing CFD-UQ. 

Check the docs:  [MITTP-UQ documentation](docs/index.md)


# Formulation

Same framework as `MITTP_UQ`, without the nugget. Only the covariance diagonal differs, in `driver/src/grf_remote.py` and `driver/src/grf_remote_tr.py`.

```python
        C = self.s_2 / g * u * scipy.special.k1(u)   # u = sqrt(2) * r / l
        np.fill_diagonal(C, self.s_2 / g)            # MITTP_UQ: self.s_2 / g * np.sqrt(2)
```

$$
\boxed{C(r) = C_{\text{Matérn}}(r)}
$$

With $\nu = 1$ ($\Gamma(1) = 1$):

$$C(r)=\sigma^2\,\sqrt2\,\frac{r}{\ell}\,K_1\!\left(\sqrt2\,\frac{r}{\ell}\right),\qquad C(0)=\sigma^2,\qquad \ell=\frac{k_{l0}\,\overline{\mathrm{ILS}}}{2}$$

## Relation to MITTP_UQ

$$C_{\text{MITTP\_UQ}} = C + (\sqrt2-1)\,\sigma^2 I$$

- The eigenvectors are the same. Every eigenvalue is lower by $(\sqrt2-1)\,\sigma^2$.
- With `cov_form: mean`, the matrix can have negative eigenvalues when the ILS varies sharply. Without the nugget they are lower, so more may be clipped to zero. Check `D_raw.csv`.
