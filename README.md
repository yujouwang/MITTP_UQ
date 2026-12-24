# MITTP_UQ · Paciorek–Schervish Matérn, normalized length scale

Codes for performing CFD-UQ. 

Check the docs:  [MITTP-UQ documentation](docs/index.md)


# Formulation

Same framework as `MITTP_UQ_4_Paciorek`, with the length scale normalized by the domain size. The change is in `driver/src/grf_remote.py` and `driver/src/grf_remote_tr.py`.

```python
        L = k_l0 * (l_dom / n_dom) * ils / ils_peak        # MITTP_UQ_4: k_l0 * ils
        L = np.minimum(L, l_max)                           # MITTP_UQ_4: no cap
```

$$
\boxed{\phi=\exp(g),\qquad g\sim\mathcal{GP}(0,\,C),\qquad C_{ij}=\sigma^2\left(\frac{L_iL_j}{L_{ij}^2}\right)^{3/2}u_{ij}\,K_1(u_{ij})}
$$

$$u_{ij}=\frac{2\sqrt2\,r_{ij}}{L_{ij}},\qquad L_{ij}^2=\frac{L_i^2+L_j^2}{2},\qquad L_i=\min\left(k_{l0}\,\frac{l_\mathrm{dom}}{n_\mathrm{dom}}\,\frac{\mathrm{ILS}_i}{\mathrm{ILS}_\mathrm{peak}},\ l_\mathrm{max}\right),\qquad C_{ii}=\sigma^2=\texttt{s\_2}$$

| Symbol | Meaning |
|---|---|
| $l_\mathrm{max}$ | Longest extent of the random-field points |
| $\mathrm{ILS}_\mathrm{peak}$ | 99th percentile of the ILS, over the points with ILS ≤ $l_\mathrm{max}$ |
| $l_\mathrm{dom}$ | Longest extent of the points with $\eta\,\mathrm{ILS}_\mathrm{peak}$ ≤ ILS ≤ $l_\mathrm{max}$ |
| $\eta$, $n_\mathrm{dom}$ | `domain_norm.eta` (0.05) and `domain_norm.n_dom` (5) |

## Relation to MITTP_UQ_4_Paciorek

- The kernel, variance and transform are unchanged. Only $L_i$ differs.
- The domain sets the size of $L$. The ILS sets only its spatial shape, so multiplying the whole ILS field by a constant changes nothing while the same points stay below $l_\mathrm{max}$.
- Except where the cap acts, $L_i$ is the framework 4 value times one constant per case, $l_\mathrm{dom}/(n_\mathrm{dom}\,\mathrm{ILS}_\mathrm{peak})$.
- The references come from the base ILS. Discretization error therefore still changes $L$.
- The normalization is the one in `MITTP_UQ_PS`.

## Settings

- `domain_norm` accepts `eta` and `n_dom`. Omitted values take the defaults. It cannot be switched off: use `MITTP_UQ_4_Paciorek` instead.
- `ils_norm` (point-spacing normalization) is not available here and raises an error.
- `cov_form` defaults to `paciorek`. `mean` raises an error.
- See the [driver documentation](docs/api/driver.md).
