# Series 10 – Ex. 3 · GBM: momenti di EM e errore debole

**Lezione 12.**

## Testo
EM per il GBM: $Y_{n+1}=(1+\mu\Delta t+\sigma\Delta W_n)Y_n$.
1) $\mathbb E Y_{n+1}=(1+\mu\Delta t)\mathbb E Y_n$, quindi $\mathbb E Y_N\to e^{\mu T}\mathbb E X_0$.
2) $\mathbb E Y_{n+1}^2=((1+\mu\Delta t)^2+\sigma^2\Delta t)\mathbb E Y_n^2$, quindi $\mathbb E Y_N^2\to e^{(2\mu+\sigma^2)T}\mathbb E X_0^2$.
3) Plot dell'errore debole con $\mu=2$, $\sigma=0.1$, $X_0=1$, $T=1$, $M=10^4$.

## Idea (punti 1–2)
- $\Delta W_n$ è indipendente da $Y_n$, ha media 0 e $\mathbb E\Delta W_n^2=\Delta t$. Prendendo l'attesa dell'iterazione (o del suo quadrato) i termini con $\Delta W_n$ di potenza dispari spariscono.
- Limite: $(1+\mu T/N)^N\to e^{\mu T}$ e $\big((1+\mu\Delta t)^2+\sigma^2\Delta t\big)^N=\big(1+(2\mu+\sigma^2)\Delta t+O(\Delta t^2)\big)^N\to e^{(2\mu+\sigma^2)T}$.
- Lo sviluppo $(1+a\Delta t)^N=e^{aT}\big(1-\tfrac{a^2T}{2}\Delta t+O(\Delta t^2)\big)$ mostra **direttamente** che l'errore debole è di ordine 1.

## Risultati
![](figures/gbm_weak.png)

Errore esatto (formula chiusa): pendenza 0.98 sia per $\varphi(x)=x$ sia per $\varphi(x)=x^2$. Le curve MC seguono quelle esatte finché il bias è sopra il rumore MC. Gli ultimi punti oscillano, ed è per questo che la pendenza MC risulta "1.2".
