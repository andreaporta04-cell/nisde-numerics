# Series 9 – Ex. 3 · Simulazione di $\mathbb E[X_n^2]$ per il θ-metodo con $\Delta t=2$

**Lezione 11.** Codice del prof: `numerical_stability_02.m`.

## Testo
$dX=\lambda X\,dt+\mu X\,dW$, con $T=500$, $X_0=1$, $\lambda=-1.1$, $\mu=1$ e $\Delta t=2$. Simulare $\mathbb E[X_n^2]$ per $\theta=0,\tfrac12,1$ e commentare.

## Idea
- L'SDE è stabile in media quadratica: $2\lambda+\mu^2=-1.2<0$.
- Per $\theta=0$ (EM) la condizione è $h<\frac{-(2\lambda+\mu^2)}{\lambda^2}=0.99$. Con $h=2$ lo schema è **instabile**: $r_0=3.44$.
- Per $\theta=\tfrac12$ e $\theta=1$: $r=0.456$ e $r=0.293$, quindi stabile.

## Risultati
![](figures/ms_theta_dt2.png)

| θ | $r_\theta$ | comportamento |
|---|---|---|
| 0 | 3.440 | esplode |
| 1/2 | 0.456 | decade |
| 1 | 0.293 | decade |

**Commento importante (da scrivere al test):** la stima Monte Carlo (linee continue) **non coincide** con il valore esatto $r_\theta^n$ (tratteggiato). Per $\theta=0$ resta molto sotto, per $\theta=\tfrac12,1$ decade più in fretta.
Il motivo: $X_n=\prod_k(\text{fattore}_k)\,X_0$ ha una distribuzione **lognormale-like con code pesantissime**. $\mathbb E[X_n^2]$ è dominato da eventi rarissimi che con $M=100$ (o anche $10^4$) cammini non si vedono mai. Il comportamento tipico di un cammino è governato da $\mathbb E\log|\text{fattore}|$ (stabilità asintotica), non da $\mathbb E[\text{fattore}^2]$. La conclusione qualitativa (θ=0 instabile, θ≥1/2 stabile) resta comunque corretta.
