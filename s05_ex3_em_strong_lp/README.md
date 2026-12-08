# Series 5 – Ex. 3 · Errori forti in $L^p$ di EM: rumore moltiplicativo e additivo

**Lezioni 7–8.**

## Testo
$e^{s,p}_{\Delta t}=(\mathbb E|Y_N-X_T|^p)^{1/p}$. (a) GBM con $\lambda=2$, $\mu=1$: $e\le C_p\Delta t^{1/2}$. (b) $dX=-\lambda Xdt+\mu dW$ (rumore additivo): $e\le C_p\Delta t$. Usare $M=10^5$, $\delta t=2^{-10}$, $\Delta t=2^l\delta t$ con $l=1..5$. Stimare $C_p$.

## Idea
- **Rumore additivo:** $\sigma'=0$, quindi il termine di Milstein $\tfrac12\sigma\sigma'(\Delta W^2-\Delta t)$ è nullo: **EM coincide con Milstein** e ha ordine 1.
- Per (b) la soluzione esatta sullo stesso cammino richiede $J=\int e^{-\lambda(t-s)}dW$. Si simula la coppia gaussiana $(\Delta W,J)$ sulla griglia fine (`common.brownian.ou_increments`) e si aggiorna esattamente $X_{t+h}=e^{-\lambda h}X_t+\mu J$.
- $C_p$ cresce con $p$: i momenti alti dell'errore sono dominati dalle code.

## Risultati
![](figures/gbm_lp.png) ![](figures/ou_lp.png)

| | p=1 | p=2 | p=4 |
|---|---|---|---|
| GBM: pendenza | 0.52 | 0.64 | 0.82 |
| GBM: $C_p\approx e/\Delta t^{1/2}$ | 4.2 | 9.4 | 61 |
| OU: pendenza | **1.01** | **1.01** | **1.01** |
| OU: $C_p\approx e/\Delta t$ | 0.42 | 0.52 | 0.67 |

Per il GBM con $p=2,4$ la pendenza è sopra 1/2: è un regime **pre-asintotico**. Con $\mu=1$ il GBM ha code pesanti, gli errori per $\Delta t$ grande sono gonfiati da pochi cammini estremi e la stima MC di $\mathbb E|\cdot|^4$ è instabile. Su $\Delta t$ più piccoli la pendenza scende verso 1/2.
