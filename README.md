# NISDE – esercizi numerici in Python

Corso *Numerical Integration of Stochastic Differential Equations*, prof. Fabio Nobile (EPFL), autunno 2026.
I codici del prof sono in MATLAB: qui sono tradotti e **verificati** in Python (numpy, scipy, matplotlib). In ogni cartella il `README.md` contiene il testo, l'idea del metodo, i risultati attesi e quelli ottenuti con i plot.

```bash
pip install numpy scipy matplotlib
python s07_ex1_em_milstein_strong/solution.py     # ogni solution.py è autonomo, salva i plot in figures/
```

## Per il test: da dove partire

| Ti chiedono… | Parti da | Cosa cambiare |
|---|---|---|
| ordine **forte** di uno schema (plot log-log di $E\|X_T-Y_N\|$) | `templates/strong_convergence.py` | `f`, `g`, `dg`, `exact` (oppure `None` per usare un riferimento fine), `ks`, `M` |
| ordine **debole** ($\|E\varphi(X_T)-E\varphi(Y_N)\|$) | `templates/weak_convergence.py` | `f`, `g`, `phi`, `exact_value`, tipo di incrementi |
| **stabilità in media quadratica** / θ-metodo | `templates/ms_stability.py` | `lam`, `mu`, `h`, `thetas` |
| drift superlineare (tamed / implicito) | `s08_ex3`, `s08_ex4` | `b`, `db`, `s` |
| Milstein, derivative-free, rumore commutativo | `s07_ex1/2/3` | |
| schemi deboli di ordine 2, Talay–Tubaro | `s11_ex2`, `s11_ex3` | |
| Feynman–Kac / PDE via SDE | `s11_ex1` | `c`, `f`, `phi`, soluzione esatta |
| particelle / McKean–Vlasov / random batch | `s12_ex3`, `s12_ex4` | drift di interazione |

### Le 5 regole che il prof controlla sempre
1. **Convergenza forte: stesso cammino browniano** per la soluzione esatta (o di riferimento) e per tutti i $\Delta t$. Gli incrementi si generano sulla griglia fine e si **sommano** (`common.brownian.coarsen`).
2. **Convergenza debole: confronta il bias con l'errore Monte Carlo** $\sigma/\sqrt M$. Se la curva si appiattisce stai vedendo rumore, non il bias: aumenta $M$ oppure **accoppia** con la soluzione esatta (variabile di controllo, vedi `s10_ex1`).
3. **SDE lineari:** $\mathbb E[Y_N]$ (e spesso $\mathbb E[Y_N^2]$) si calcola **esattamente** con una ricorrenza deterministica. È ottimo per controllare il codice e per avere una curva senza rumore.
4. **Plot:** sempre in log-log, con la retta di riferimento $C\Delta t^p$ e la pendenza stimata col fit (`common.convergence.convergence_plot` stampa e disegna tutto).
5. **Seed fissato** (`np.random.default_rng(seed)`), così i risultati sono riproducibili.

## Struttura

```
common/
  brownian.py      incrementi, coarsen (stesso cammino su griglie diverse), v.a. a 2/3 punti, (dW, J) per OU
  schemes.py       EM, Milstein, Milstein derivative-free, θ-metodo (lineare e generale con Newton),
                   tamed EM/Milstein, Milstein–Talay (ordine debole 2), derivative-free ordine debole 2, simulate()
  convergence.py   errore forte/debole (+ errore standard MC), fit della pendenza, plot log-log, tabella
templates/         i 3 template da copiare durante il test
sXX_exY_nome/      un esercizio per cartella: README.md + solution.py + figures/
```

## Indice degli esercizi

| Cartella | Argomento | Lezione | Risultato |
|---|---|---|---|
| [s02_ex5_brownian_bridge](s02_ex5_brownian_bridge) | Brownian bridge da $x$ a $y$ | 2 | media e varianza ✓ |
| [s02_ex6_brownian_refinement](s02_ex6_brownian_refinement) | raffinare un cammino browniano | 2 | varianze $\alpha h$, $(1-\alpha)h$ |
| [s03_ex2_lambda_integral_ito_stratonovich](s03_ex2_lambda_integral_ito_stratonovich) | somme con punto intermedio $\lambda$: Itô e Stratonovich | 3 | $L^2$ rate 0.5, $E=\lambda t$ |
| [s04_ex6_gbm_em_paths](s04_ex6_gbm_em_paths) | GBM esatto contro cammini EM | 5, 7 | grafico |
| [s05_ex1_bm_mean_variations](s05_ex1_bm_mean_variations) | media di BM, $V^2\to t$, $V^1\to\infty$ | 2 | ✓ |
| [s05_ex2_em_max_error_cdf](s05_ex2_em_max_error_cdf) | legge limite di $\max\|X-Y\|/\sqrt{\Delta t}$ | 7–8 | CDF stabile |
| [s05_ex3_em_strong_lp](s05_ex3_em_strong_lp) | errori forti $L^p$: GBM e OU additivo | 7–8 | ~0.5 / 1.01 |
| [s06_ex2_exit_time_mc](s06_ex2_exit_time_mc) | tempi di uscita (Feynman–Kac) via MC | 6 | bias $\sqrt{\Delta t}$ |
| [s06_ex3_reversed_ou](s06_ex3_reversed_ou) | OU invertito nel tempo (score) | 6 | ✓ |
| [s07_ex1_em_milstein_strong](s07_ex1_em_milstein_strong) | EM contro Milstein, ordine forte (GBM) | 8–9 | 0.52 / 0.98 |
| [s07_ex2_milstein_derivative_free](s07_ex2_milstein_derivative_free) | Milstein e derivative-free ($\hat Z$, $\tilde Z$) | 9 | ~0.95 tutti |
| [s07_ex3_milstein_commutative_noise](s07_ex3_milstein_commutative_noise) | Milstein con 2 BM, rumore commutativo | 9 | 1.03 |
| [s07_ex4_heun_inconsistent](s07_ex4_heun_inconsistent) | Heun stocastico → Stratonovich | 9 | $E Y_N\to e^2$ |
| [s07_ex5_theta_method_ou_density](s07_ex5_theta_method_ou_density) | θ-metodo su OU: stabilità, legge stazionaria | 7, 11 | solo θ=1/2 esatto |
| [s08_ex2_em_divergence_superlinear](s08_ex2_em_divergence_superlinear) | divergenza di EM con drift superlineare | 10 | $E\|Y_N\|\to\infty$ |
| [s08_ex3_implicit_tamed_euler_milstein](s08_ex3_implicit_tamed_euler_milstein) | implicito / tamed / tamed Milstein, $-X^5$ | 10 | 0.56 / 0.63 / 1.10 |
| [s08_ex4_langevin_10d_implicit_tamed](s08_ex4_langevin_10d_implicit_tamed) | Langevin in $\mathbb R^{10}$, Newton vettoriale | 10 | 0.97 / 1.04 |
| [s09_ex1_theta_ms_stability_domains](s09_ex1_theta_ms_stability_domains) | domini $S_\theta$ di stabilità in media quadratica | 11 | grafici |
| [s09_ex3_theta_ms_simulation](s09_ex3_theta_ms_simulation) | $E[X_n^2]$, θ-metodo con $\Delta t=2$ | 11 | θ=0 instabile |
| [s09_ex4_weak_theta_stability](s09_ex4_weak_theta_stability) | θ-metodo debole: stabilità in media quadratica e asintotica | 11–12 | grafici |
| [s10_ex1_em_weak_gbm](s10_ex1_em_weak_gbm) | ordine debole di EM, naive vs accoppiato | 12 | 0.93–0.97 |
| [s10_ex2_modified_em_two_point](s10_ex2_modified_em_two_point) | EM con incrementi $\pm\sqrt h$ | 12 | 0.97 |
| [s10_ex3_gbm_weak_moments](s10_ex3_gbm_weak_moments) | momenti di EM per il GBM | 12 | 0.98 |
| [s10_ex4_langevin_weak](s10_ex4_langevin_weak) | momenti di EM per OU | 12 | 1.00 |
| [s10_ex5_implicit_weak_drift_correction](s10_ex5_implicit_weak_drift_correction) | schema implicito: $\hat a=a-bb'$ | 12 | 1.00 vs non converge |
| [s11_ex1_feynman_kac_weak](s11_ex1_feynman_kac_weak) | PDE con reazione e forzante via Feynman–Kac | 13 | 1.12 |
| [s11_ex2_talay_tubaro_extrapolation](s11_ex2_talay_tubaro_extrapolation) | estrapolazione di Talay–Tubaro | 13 | 1 / 2 / 3 |
| [s11_ex3_milstein_talay_weak2](s11_ex3_milstein_talay_weak2) | Milstein–Talay e derivative-free, ordine debole 2 | 13 | ~1.8→2 |
| [s12_ex3_mckean_vlasov_ou_particles](s12_ex3_mckean_vlasov_ou_particles) | McKean–Vlasov OU: errore in tempo, di particelle, totale | 14 | 1.03 / $M^{-1/2}$ |
| [s12_ex4_kuramoto_random_batch](s12_ex4_kuramoto_random_batch) | Kuramoto: EM contro Random Batch | 14 | 0.99 / 0.50 |
| [test2_milstein_levy_area](test2_milstein_levy_area) | **Test 2**: Milstein non commutativo, area di Lévy via Fourier | 9 | 0.49 / $P=c/h$: 0.985 |

Gli esercizi solo teorici (tutta la Series 1, per esempio Series 9 Ex. 2, Series 12 Ex. 1–2) non sono qui: sono nelle soluzioni PDF del corso. Series 3 Ex. 2 e Series 6 Ex. 2–3 sono teorici, ma qui c'è una verifica numerica dei risultati. Series 4 Ex. 7 coincide con Series 10 Ex. 4.
