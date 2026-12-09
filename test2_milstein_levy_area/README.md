# Test 2 (9 dicembre 2026) · Milstein con rumore non commutativo e area di Lévy

**Lezione 9** (Milstein, integrali iterati, aree di Lévy). Esercizio di valutazione, 1h, consegnato come `TEST_2_NISDE_PORTA_ANDREA.zip`.

```bash
cd test2_milstein_levy_area
python point2.py      # ~5 s
python point4.py      # ~20 s
```

## Testo
$X^1_t=\int_0^t dW^1_s$, $X^2_t=\int_0^t X^1_s\,dW^2_s$, $X_0=(0,0)$, $T=1$, errore forte $(\mathbb E|X_T-Y_N|^2)^{1/2}$ con $M=1000$.
1) Il rumore non è commutativo. 2) Milstein "commutativo" (1.2), $Y^2_{n+1}=Y^2_n+Y^1_n\Delta W^2_n+\tfrac12\Delta W^1_n\Delta W^2_n$, confrontato con EM (riferimento: EM con $\Delta t$ piccolo). 3) Dimostrare che (1.2) ha ordine forte 1/2 ed errore quadratico medio esatto di EM. 4) Milstein completo (1.3) con $I^{1,2}_n$ approssimato dalla formula di Fourier (1.4) troncata a $P$: $P=2,8,32$ e $P=\lceil c/h\rceil$.

## Idea
- **1)** $\sigma^1=(1,0)$, $\sigma^2=(0,x_1)$, quindi $L^1\sigma^2=(0,1)\ne L^2\sigma^1=0$: il rumore non è commutativo. Nel Milstein resta solo $L^1\sigma^2 I^{1,2}_n$ e
$I^{1,2}_n=\tfrac12\Delta W^1_n\Delta W^2_n+\tfrac12A_n$ (perché $[W^1,W^2]=0$). Lo schema (1.2) è il Milstein completo **senza l'area di Lévy** $A_n=I^{1,2}_n-I^{2,1}_n$.
- **3) Il trucco:** $Y^1_n=X^1_{t_n}$ è esatto e $X^2_{t_{n+1}}-X^2_{t_n}=X^1_{t_n}\Delta W^2_n+I^{1,2}_n$. Quindi l'errore è **esattamente** $\sum_nI^{1,2}_n$ per EM e $\tfrac12\sum_nA_n$ per (1.2): somme di termini indipendenti e centrati.
Con $\mathbb E|I^{1,2}|^2=\mathbb E|I^{2,1}|^2=h^2/2$ e $\mathbb E[I^{1,2}I^{2,1}]=0$ (regola del prodotto di Itô) si ottiene
$$\mathbb E|X_T-Y^{EM}_N|^2=\tfrac{T}{2}h,\qquad \mathbb E|X_T-Y^{(1.2)}_N|^2=\tfrac{T}{4}h .$$
Sono **uguaglianze**: l'ordine è esattamente 1/2, e (1.2) migliora solo la costante, di un fattore $1/\sqrt2$.
- **4) Accoppiamento:** la formula (1.4) è il troncamento di un'unica serie, e $\sqrt{h\rho_p}\,\mu_{j,p}$ rappresenta la coda lineare in $\Delta W$. Per confrontare cutoff diversi **sullo stesso cammino** si usano gli stessi $\xi_{j,r}$, $\eta_{j,r}$ e
$\sqrt{\rho_p}\mu_{j,p}=\frac{1}{\pi\sqrt2}\sum_{p<r\le P_{ref}}\frac{\xi_{j,r}}{r}+\sqrt{\rho_{P_{ref}}}\mu_{j,P_{ref}}$, che è ancora $\mathcal N(0,1)$.
Riferimento: (1.3) sulla stessa griglia con $P_{ref}=1024$. Con l'integrale esatto, (1.3) è la soluzione esatta, quindi l'unico errore è il troncamento.
Previsione: $\mathbb E|X_T-Y_N|^2=\frac{Th}{2\pi^2}\sum_{r>P}r^{-2}\approx\frac{Th}{2\pi^2P}$. Con $P$ fisso l'ordine resta 1/2 (con costante $\propto P^{-1/2}$); con $P=c/h$ l'ordine diventa **1**.

## Risultati
![](figures/point2_strong_error.png)
![](figures/point4_strong_error.png)

| | ordine osservato | teoria |
|---|---|---|
| EM | 0.49 | 1/2, costante $\sqrt{T/2}$ |
| (1.2) | 0.49 | 1/2, costante $\sqrt T/2$ |
| (1.3), $P=2,8,32$ | 0.50 / 0.50 / 0.50 | 1/2 |
| (1.3), $P=\lceil1/h\rceil$ | **0.985** | 1 |

Teoria completa dei punti 1 e 3: [`point1.pdf`](point1.pdf), [`point3.pdf`](point3.pdf).
