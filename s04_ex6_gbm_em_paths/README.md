# Series 4 – Ex. 6 · GBM: soluzione esatta e cammini di Euler–Maruyama

**Lezioni 5 e 7.** Codice del prof: `Exercise3.m` (Series 4).

## Testo
$dX=\lambda Xdt+\mu XdW$ con $\lambda=2$, $\mu=1$. 1) Soluzione in forma chiusa. 2) Un cammino con $\delta t=2^{-8}$ su $[0,1]$, e EM con $\Delta t=2^4\delta t$ e $2^2\delta t$ **sullo stesso cammino**.

## Idea
- Itô su $\log X$: $d\log X=(\lambda-\tfrac12\mu^2)dt+\mu dW$, quindi $X_t=X_0e^{(\lambda-\mu^2/2)t+\mu W_t}$.
- Gli incrementi grossi si ottengono come $W(t_{k+R})-W(t_k)$ dal cammino fine: è la stessa regola del "coarsen" usata in tutti gli studi di convergenza forte.

## Risultati
![](figures/gbm_em_paths.png)

Al tempo finale: con $\Delta t=1/16$ l'errore è 0.53, con $\Delta t=1/64$ è 0.016. Con passo più fine EM segue il cammino esatto.

*(Series 4 Ex. 7, Langevin e errore debole, è identico a Series 10 Ex. 4: vedi `s10_ex4_langevin_weak`.)*
