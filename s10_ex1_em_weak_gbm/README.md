# Series 10 – Ex. 1 · Ordine debole 1 di Euler–Maruyama (GBM)

**Lezione 12.** Codice del prof: `EM_08.m`.

## Testo
$dX=\lambda X\,dt+\mu X\,dW$ con $\lambda=2$, $\mu=1$, $X_0=1$, $T=1$. Verificare numericamente che $e^w_{\Delta t}=|\mathbb E Y_N-\mathbb E X_T|\le C\Delta t$, sapendo che $\mathbb E X_T=X_0e^{\lambda T}$.

## Idea
L'ordine debole 1 di EM viene dall'errore locale debole $O(\Delta t^2)$ (Itô–Taylor), sommato su $N=T/\Delta t$ passi tramite l'equazione di Kolmogorov backward.

**Trappola numerica:** con $\mu=1$ la varianza di $X_T$ è enorme, $e^{2\lambda T}(e^{\mu^2T}-1)\approx 94$. L'errore Monte Carlo $\approx\sqrt{94/M}\approx0.1$ è più grande del bias per $\Delta t\lesssim 2^{-7}$, quindi la stima "naive" non mostra nessuna pendenza.

Ci sono tre modi di stimare lo stesso errore:
1. **naive**: $|\overline{Y_N}-e^{\lambda T}|$;
2. **accoppiato (variabile di controllo)**: $|\overline{Y_N-X_T}|$ con $X_T$ esatto **sullo stesso cammino**. Ha la stessa media, perché $\mathbb E X_T$ è noto, ma la varianza è molto più piccola: è dell'ordine dell'errore forte al quadrato;
3. **esatto**: per un'SDE lineare $\mathbb E[Y_{n+1}]=(1+\lambda\Delta t)\mathbb E[Y_n]$, quindi $\mathbb E Y_N=(1+\lambda\Delta t)^N$.

## Risultati
![](figures/em_weak_gbm.png)

Pendenze osservate: naive 0.46 (è rumore), accoppiato **0.93**, esatto **0.97**. L'errore standard MC dello stimatore naive (~0.09) è costante: sotto quella soglia non si misura il bias.
