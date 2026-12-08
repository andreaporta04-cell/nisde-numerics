# Series 10 – Ex. 2 · EM debole con incrementi discreti

**Lezione 12.** Codice del prof: `Exercise1.m` (cartella Series 10).

## Testo
$X_{n+1}=X_n+f(X_n)h+g(X_n)\xi_n$ con $\xi_n$ indipendenti, $\mathbb E\xi=0$, $\mathbb E\xi^2=h$, $\mathbb E\xi^3=0$, $\mathbb E\xi^4=O(h^2)$.
i) Dare un esempio di $\xi_n$ discrete. ii) Verificare l'ordine debole 1 con $f=\lambda x$, $g=\mu x$, $\lambda=2$, $\mu=0.1$, $X_0=1$, $T=1$, $h=2^{-i}$ per $i=4..10$ e $M=10^4$.

## Idea
Nella dimostrazione dell'ordine debole (espansione di Taylor di $\mathbb E[\psi(Y_{n+1})|\mathcal F_n]$) compaiono solo i **momenti** di $\Delta W$ fino al quarto. La distribuzione gaussiana non serve: basta che i primi 3 momenti coincidano e che il quarto sia $O(h^2)$.

**i)** $\mathbb P(\xi=\pm\sqrt h)=\tfrac12$: si ha $\mathbb E\xi^2=h$, $\mathbb E\xi^3=0$, $\mathbb E\xi^4=h^2$. È più economica da generare (basta un lancio di moneta).

## Risultati
![](figures/modified_em_weak.png)

Pendenza esatta 0.97. Quella MC è 0.86 perché all'ultimo punto ($h=2^{-10}$) il bias ($0.014$) è vicino a 2 errori standard ($2\times0.0074$). Con $M=10^4$ il punto più fine è già al limite della risoluzione MC.
