# Series 2 – Ex. 5 · Brownian bridge

**Lezione 2.** Codice del prof: `Exercise4.m` (Series 2).

## Testo
i) $Z(t)=B(t)-\tfrac tTB(T)$ è un Brownian bridge, cioè ha $\mathrm{Cov}(Z_t,Z_s)=\min(s,t)-\frac{st}{T}$. ii) Costruire un processo gaussiano con $X(0)=x$, $X(T)=y$, media $x-\tfrac tT(x-y)$ e la stessa covarianza. iii) Simularlo su $[0,2]$ con $x=1$, $y=2$, $\Delta t=2^{-4},2^{-6},2^{-8}$ e $M=20,200,2000$.

## Idea
- i) $\mathrm{Cov}(Z_t,Z_s)=\min(s,t)-\tfrac sT t-\tfrac tT s+\tfrac{ts}{T^2}T=\min(s,t)-\tfrac{st}{T}$, ed è gaussiano perché combinazione lineare di un processo gaussiano.
- ii) $X(t)=x-\tfrac tT(x-y)+Z(t)=x+B(t)-\tfrac tT\big(x+B(T)-y\big)$: si "aggiusta" il cammino con una retta in modo che arrivi esattamente in $y$.

## Risultati
![](figures/brownian_bridge.png)

La media empirica (rosso) si avvicina alla retta esatta (verde) come $1/\sqrt M$; $\Delta t$ cambia solo la risoluzione dei cammini. Controllo: con $M=2000$, $\mathrm{Var}\,X(T/2)\approx0.50$, uguale al valore esatto $T/4=0.5$.
