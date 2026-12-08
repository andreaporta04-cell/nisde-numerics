# Series 3 – Ex. 2 · Somme di Riemann con punto intermedio: Itô e Stratonovich

**Lezione 3.** Illustrazione numerica di un esercizio teorico.

## Testo
$I(P,\lambda)=\sum_jW(t_j^\lambda)\big(W(t_j)-W(t_{j-1})\big)$ con $t_j^\lambda=t_{j-1}+\lambda\Delta$.
1) $I(P,\lambda)\to I_\lambda(t)=\tfrac12W(t)^2+(\lambda-\tfrac12)t$ in $L^2$. 2) $I_\lambda$ è una martingala se e solo se $\lambda=0$.

## Idea
- $W(t_j^\lambda)=W(t_{j-1})+\big(W(t_j^\lambda)-W(t_{j-1})\big)$. Il secondo pezzo, moltiplicato per l'incremento, ha media $\lambda\Delta$, e sommando si ottiene $\lambda t$.
- La parte "Itô" $\sum W(t_{j-1})\Delta W_j=\tfrac12W_t^2-\tfrac12\sum\Delta W_j^2\to\tfrac12W_t^2-\tfrac t2$, perché la variazione quadratica tende a $t$.
- **$\lambda=0$ (Itô):** martingala, media 0. **$\lambda=\tfrac12$ (Stratonovich):** $\tfrac12W_t^2$, cioè vale la regola della catena ordinaria. **$\lambda=1$:** Itô backward.
- Nel codice $W(t_j^\lambda)$ si genera con il raffinamento via ponte browniano (Series 2 Ex. 6).

## Risultati
![](figures/lambda_integral.png)

$\|I(P,\lambda)-I_\lambda(t)\|_{L^2}\sim\Delta^{1/2}$ (pendenza 0.50 per ogni $\lambda$), e la media empirica vale $\lambda t$ (0, 0.5, 1).
