# Series 10 – Ex. 4 · Langevin (OU): momenti di EM e errore debole

**Lezione 12.**

## Testo
$dX=-\mu X\,dt+\sigma\,dW$, EM: $Y_{n+1}=(1-\mu\Delta t)Y_n+\sigma\Delta W_n$.
1) $\mathbb E Y_N\to e^{-\mu T}\mathbb E X_0$. 2) $\mathbb E Y_{n+1}^2=(1-\mu\Delta t)^2\mathbb E Y_n^2+\sigma^2\Delta t$ e
$\mathbb E Y_N^2\to e^{-2\mu T}\mathbb E X_0^2+\frac{\sigma^2}{2\mu}(1-e^{-2\mu T})$.
3) Errore debole con $\mu=2$, $\sigma=0.1$, $X_0=1$, $T=1$, $M=10^4$.

## Idea
- Il secondo momento segue una ricorrenza **affine** $m_{n+1}=\rho\, m_n+\sigma^2\Delta t$ con $\rho=(1-\mu\Delta t)^2$. La soluzione è $m_N=\rho^N m_0+\sigma^2\Delta t\frac{1-\rho^N}{1-\rho}$, e siccome $1-\rho=2\mu\Delta t-\mu^2\Delta t^2$ il secondo termine tende a $\frac{\sigma^2}{2\mu}(1-e^{-2\mu T})$.
- Rumore **additivo**: EM ha ordine forte 1, ma l'ordine debole resta 1.

## Risultati
![](figures/langevin_weak.png)

Pendenze: esatta 1.00 per $\varphi=x$ e 0.99 per $\varphi=x^2$. Il MC segue l'esatto fino a ~$\Delta t=2^{-7}$, poi il bias ($\sim10^{-3}$) scende sotto l'errore standard ($5\cdot10^{-4}$).
