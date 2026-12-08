# Series 7 – Ex. 1 · Ordine forte di Euler–Maruyama (1/2) e di Milstein (1)

**Lezioni 8–9.** Codice del prof: `time_discretization_02.m`.

## Testo
GBM $dX=\lambda Xdt+\mu XdW$ con $\lambda=2$, $\mu=1$, $X_0=1$, $T=1$, $\Delta t=2^{-i}$ ($i=5..10$), $M=10^4$. Stimare l'ordine forte di EM e di Milstein.

## Idea
- Soluzione esatta $X_T=X_0e^{(\lambda-\mu^2/2)T+\mu W_T}$, valutata **sullo stesso cammino** dello schema (incrementi fini sommati sulla griglia grossa con `bm.coarsen`).
- EM tronca l'Itô–Taylor dopo $\sigma\Delta W$. Il primo termine trascurato è $\sigma\sigma' I_{(1,1)}$, che ha norma $L^2$ pari a $O(\Delta t)$ ma **media nulla**: localmente vale $O(\Delta t)$ in $L^2$, e sommando $N$ termini a media nulla (martingala) si ottiene $O(\sqrt{N}\Delta t)=O(\Delta t^{1/2})$.
- Milstein aggiunge $\tfrac12\sigma\sigma'(\Delta W^2-\Delta t)$, quindi l'errore forte diventa $O(\Delta t)$.

## Risultati
![](figures/em_milstein_strong.png)

EM **0.52**, Milstein **0.98**.
