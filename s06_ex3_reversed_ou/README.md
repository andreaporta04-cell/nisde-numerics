# Series 6 – Ex. 3 · Processo di OU invertito nel tempo (l'idea dei modelli di diffusione)

**Lezione 6** (Fokker–Planck). Illustrazione numerica di un esercizio teorico.

## Testo
OU $dX=-Xdt+\sigma dB$ con $X_t|X_0=x_0\sim\mathcal N(e^{-t}x_0,\alpha_t)$ e $\alpha_t=\tfrac{\sigma^2}{2}(1-e^{-2t})$. 1) Fokker–Planck. 2) Cambio $t\to T-t$. 3) Una SDE $d\bar X=b(t,\bar X)dt+\sigma dB$ la cui densità sia $\rho(x,T-t\,|\,x_0)$.

## Idea
- FP in avanti: $\partial_t\rho=\nabla\cdot(x\rho)+\tfrac{\sigma^2}2\Delta\rho$.
- Ponendo $\bar\rho(x,t)=\rho(x,T-t)$ si ottiene $\partial_t\bar\rho=-\nabla\cdot(x\bar\rho)-\tfrac{\sigma^2}{2}\Delta\bar\rho$. Il Laplaciano ha il segno sbagliato, ma si riscrive $-\tfrac{\sigma^2}2\Delta\bar\rho=\tfrac{\sigma^2}{2}\Delta\bar\rho-\sigma^2\nabla\cdot(\bar\rho\nabla\log\bar\rho)$, e si ottiene una FP "vera" con drift
$$b(t,x)=x+\sigma^2\nabla\log\rho(x,T-t)\quad(\text{lo **score**}),\qquad \nabla\log\rho(x,s)=-\frac{x-e^{-s}x_0}{\alpha_s}.$$
- $\bar X_0\sim\rho(\cdot,T)$. Per $t\to T$, $\alpha_{T-t}\to0$ e lo score esplode: ci si ferma a $T-\varepsilon$.

## Risultati
![](figures/reversed_ou.png)

Con $x_0=2$, $\sigma=1$, $T=2$: gli istogrammi di $\bar X_t$ coincidono con $\mathcal N(e^{-(T-t)}x_0,\alpha_{T-t})$. A $t=1.99$ la media è 1.981 (esatta 1.980) e la varianza 0.0105 (esatta 0.0099): il processo "torna" in $x_0$.
