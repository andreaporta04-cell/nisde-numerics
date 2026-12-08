# Series 7 – Ex. 4 · Lo schema di Heun stocastico non è consistente

**Lezione 9.**

## Testo
Mostrare che Heun non è consistente per $dX=2XdW$, $X_0=1$. Hint: $\mathbb E X_t=1$, mentre $\mathbb E Y_n\not\to1$.

## Idea
- $X$ è una martingala, quindi $\mathbb E X_t=1$.
- $\bar Y=Y(1+2\Delta W)$, da cui $Y_{n+1}=Y+\tfrac12(2Y+2\bar Y)\Delta W=Y(1+2\Delta W+2\Delta W^2)$.
- $\mathbb E Y_{n+1}=(1+2\Delta t)\mathbb E Y_n$, quindi $\mathbb E Y_N=(1+2\Delta t)^N\to e^{2T}\ne1$.
- **Perché:** Heun è la regola del trapezio, e valutare $\sigma$ "a metà" approssima l'integrale di **Stratonovich**. Lo schema converge a $dX=2X\circ dW$, che in forma di Itô è $dX=2Xdt+2XdW$ (drift aggiunto $\tfrac12\sigma\sigma'=2X$). Con rumore additivo ($\sigma'=0$) Itô e Stratonovich coincidono e Heun è consistente.

## Risultati (output)
```
        dt    E[Y_N] MC    (1+2dt)^N   E[X_T]
    0.2500       5.0607       5.0625        1
    0.0625       6.5600       6.5833        1
    0.0039       7.3481       7.3319        1
limit e^(2T) = 7.3891
```
