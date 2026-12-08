# Series 10 – Ex. 5 · Schema debole implicito: perché serve $\hat a=a-bb'$

**Lezione 12.** Codice del prof: `time_discretization_10.m`.

## Testo
$Y_{n+1}=Y_n+\hat a(t_{n+1},Y_{n+1})\Delta t+b(t_{n+1},Y_{n+1})\xi_n$ con $\mathbb P(\xi_n=\pm\sqrt{\Delta t})=\tfrac12$ e $\hat a=a-bb'$.
1) Esistenza e unicità se $L(\Delta t+\sqrt{\Delta t})<1$. 2) Mostrare numericamente che converge debolmente, mentre con $a$ al posto di $\hat a$ no (GBM con $\mu=-1$, $\sigma=0.3$, $X_0=1$, $M=10^5$). 3) Ordine debole 1.

## Idea
**1)** $Y_{n+1}$ è un punto fisso di $\Phi(y)=Y_n+\hat a(y)\Delta t+b(y)\xi_n$. Siccome $|\xi_n|=\sqrt{\Delta t}$, si ha $|\Phi(y)-\Phi(z)|\le L(\Delta t+\sqrt{\Delta t})|y-z|$: è una contrazione, quindi per Banach la soluzione esiste ed è unica.

**2) Il cuore dell'esercizio.** Valutare la diffusione nel punto **finale** non è innocuo:
$$
b(Y_{n+1})\xi_n = b(Y_n)\xi_n + b'(Y_n)\underbrace{(Y_{n+1}-Y_n)}_{\approx b(Y_n)\xi_n}\xi_n+\dots
\;\Rightarrow\; \mathbb E[\cdot\,|\mathcal F_n]\ni b'b\,\mathbb E\xi_n^2 = bb'\,\Delta t .
$$
Compare quindi un **drift spurio** $+bb'$, cioè lo schema con $a$ approssima l'SDE con drift $a+bb'$. Togliendo $bb'$ dal drift ($\hat a$) si compensa esattamente.
Per il GBM lo schema con $a$ converge a $\mathbb E X_T=e^{(\mu+\sigma^2)T}$ invece di $e^{\mu T}$.

Per il GBM lo schema è lineare: $Y_{n+1}=Y_n/(1-c\Delta t-\sigma\xi_n)$, quindi $\mathbb E Y_N$ si calcola **esattamente** come $\Big[\tfrac12\Big(\tfrac{1}{1-c\Delta t-\sigma\sqrt{\Delta t}}+\tfrac{1}{1-c\Delta t+\sigma\sqrt{\Delta t}}\Big)\Big]^N$.

## Risultati
![](figures/implicit_weak.png)

| schema | pendenza (esatta) | limite di $\mathbb E Y_N$ |
|---|---|---|
| con $\hat a=a-bb'$ | **1.00** | $e^{-1}=0.3679$ ✓ |
| con $a$ | 0.05 (non converge) | $e^{-0.91}=0.4025$ ✗ (errore 0.035) |
