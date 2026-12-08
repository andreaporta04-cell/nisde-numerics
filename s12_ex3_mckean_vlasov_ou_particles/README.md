# Series 12 – Ex. 3 · McKean–Vlasov OU: errore in tempo, errore di particelle, errore totale

**Lezione 14** (sistemi di particelle interagenti, propagation of chaos).

## Testo
$dX_t=(\mathbb E[X_t]-X_t)dt+\sigma_0dW_t$ e il sistema di particelle
$dX^{i,M}_t=(m^M_t-X^{i,M}_t)dt+\sigma_0dW^i_t$ con $m^M_t=\frac1M\sum_jX^{j,M}_t$.
1) Buona posizione. 2) Soluzioni esplicite e $\mathbb E|X^{i,M}_T-X^i_T|^2$ per $\xi=0$. 3) EM con $M=32$: convergenza forte in $\Delta t$. Perché l'ordine osservato è migliore di 1/2? 4) Errore di particelle per $M\to\infty$ ed errore totale.

## Idea
**1)** $b(x,\mu)=\int z\,\mu(dz)-x$ è Lipschitz in $x$ e in $\mathcal W_2$ (infatti $|\int z\,d\mu-\int z\,d\nu|\le\mathcal W_1\le\mathcal W_2$), e il rumore è costante. Valgono (H1)–(H2), quindi entrambi i problemi sono ben posti.

**2) Le formule chiave** (con $J^i_t=\int_0^te^{-(t-s)}dW^i_s$ e la barra per la media empirica):
- limite di campo medio: $\mathbb E X_t=\mathbb E\xi$ è costante, quindi è un OU, e con $\xi=0$ si ha $X^i_t=\sigma_0J^i_t$;
- particelle: sommando su $i$ **l'interazione si cancella**, quindi $dm^M=\sigma_0\,d\overline W$ e $m^M_t=\sigma_0\overline W_t$; le deviazioni $D^i=X^{i,M}-m^M$ sono OU, quindi
$X^{i,M}_t=\sigma_0\overline W_t+\sigma_0(J^i_t-\overline J_t)$;
- $X^{i,M}_T-X^i_T=\sigma_0(\overline W_T-\overline J_T)$, cioè la media di $M$ v.a. i.i.d., e
$$\mathbb E|X^{i,M}_T-X^i_T|^2=\frac{\sigma_0^2}{M}\Big(T-2(1-e^{-T})+\tfrac{1-e^{-2T}}2\Big)=O(M^{-1}).$$

**3) Simulazione esatta accoppiata:** $(\Delta W,J_h)$ sono congiuntamente gaussiani su ogni intervallo, con $\mathrm{Cov}=1-e^{-h}$ e $\mathrm{Var}J_h=(1-e^{-2h})/2$ (`common.brownian.ou_increments`), e si aggiorna $J_{t+h}=e^{-h}J_t+J_h$. EM usa gli **stessi** $\Delta W$, sommati sulla griglia grossa.
**Ordine 1 e non 1/2:** il rumore è **additivo**, quindi EM coincide con Milstein (il termine $\sigma\sigma'=0$) e ha ordine forte 1.

**4)** L'errore totale contro il limite di campo medio si scompone in errore in tempo più errore di particelle:
$E_{tot}\approx E_{time}(\Delta t)+C/\sqrt M$. Con $M$ fissato **non va a zero** per $\Delta t\to0$, ma si ferma a $\sqrt{c/M}$.

## Risultati
![](figures/time_error.png) ![](figures/particle_error.png)
![](figures/total_error.png)

- $E_{time}$: pendenza **1.03** (ordine 1).
- $E_{part}(M)$: pendenza **−0.50**, cioè $M^{-1/2}$ come previsto.
- $E_{tot}$ con $M=32$ si stabilizza a $0.072$, che coincide con il valore teorico $\sqrt{c/M}=0.0725$.
