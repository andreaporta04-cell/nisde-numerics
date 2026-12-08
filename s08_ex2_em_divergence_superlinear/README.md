# Series 8 – Ex. 2 · Euler–Maruyama diverge con drift superlineare

**Lezione 10** (teorema di Hutzenthaler–Jentzen–Kloeden).

## Testo
$dX=-10\,\mathrm{sgn}(X)|X|^{1.1}dt+4dW$ su $[0,10]$ con $X_0=0$. 1) Il drift è superlineare. 2) Stimare $\mathbb E|Y_N|$ con EM, per $N=1..53$ e $M=10^4$; plot semilogaritmico.

## Idea
- **1)** $|b(x)|/|x|=10|x|^{0.1}\to\infty$.
- **Meccanismo di esplosione:** se $|Y_n|$ è abbastanza grande da avere $10\Delta t|Y_n|^{0.1}>2$, il passo di drift **scavalca** lo zero, cioè $|Y_{n+1}|\approx10\Delta t|Y_n|^{1.1}\gg|Y_n|$, e da lì la crescita è doppiamente esponenziale. L'evento che innesca tutto ha probabilità piccolissima (coda gaussiana), ma l'esplosione è così grande che $\mathbb E|Y_N|\to\infty$. Questo succede anche se l'SDE esatta ha tutti i momenti limitati (il drift riporta verso 0).
- Morale: EM **non** converge in $L^p$ per drift superlineari, servono schemi implicito o tamed (Ex. 3–4).

## Risultati
![](figures/em_divergence.png)

$\mathbb E|Y_N|$ cresce di centinaia di ordini di grandezza ($10^{303}$ per $N=50$) e per $N=53$ va in overflow (`inf`). È la firma della divergenza dei momenti di EM.
