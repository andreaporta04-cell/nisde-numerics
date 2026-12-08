# Series 5 – Ex. 1 · Moto browniano: media, variazione quadratica e prima variazione

**Lezione 2.**

## Testo
i) Simulare $B$ su $[0,1]$ con $\Delta t=2^{-4},2^{-6},2^{-8}$ e verificare $\mathbb EB_t=0$ con 20, 200, 2000 cammini. ii) $V^2=\sum|\Delta B|^2\to t$ quasi certamente, mentre $V^1=\sum|\Delta B|\to\infty$.

## Idea
- $\mathbb E V^2=\sum\Delta t=t$ e $\mathrm{Var}\,V^2=\sum2\Delta t^2=2t\Delta t\to0$.
- $\mathbb E V^1=m\sqrt{\Delta t}\sqrt{2/\pi}=t\sqrt{2/(\pi\Delta t)}\to\infty$: i cammini **non** hanno variazione finita. Per questo serve l'integrale di Itô e non quello di Riemann–Stieltjes.
- Le variazioni si calcolano su **un solo cammino** raffinato sempre di più (incrementi fini sommati).

## Risultati
![](figures/bm_mean.png)
![](figures/variations.png)

Per $\Delta t=2^{-20}$: $V^1=817.5$ (valore atteso 817.0) e $V^2=1.001$.
