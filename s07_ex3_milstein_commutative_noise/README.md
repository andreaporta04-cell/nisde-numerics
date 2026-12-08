# Series 7 – Ex. 3 · Milstein con 2 moti browniani e rumore commutativo

**Lezione 9** (casi in cui non servono le aree di Lévy). Codice del prof: `Exercise2.m`.

## Testo
$dX=-\tfrac12Xdt+XdW_1+XdW_2$ con $X_0=1$. Il rumore è commutativo? Scrivere la soluzione esatta e verificare l'ordine forte 1 di Milstein.

## Idea
- Nel Milstein multidimensionale compaiono $\sum_{k_1,k_2}L^{k_1}\sigma^{k_2}I_{(k_1,k_2)}$, e per $k_1\ne k_2$ gli integrali $I_{(1,2)}$, $I_{(2,1)}$ contengono l'**area di Lévy**, difficile da simulare.
- **Rumore commutativo:** $L^1\sigma^2=L^2\sigma^1$. Qui $\sigma^1=\sigma^2=x$, quindi entrambi valgono $x$. Allora il termine misto diventa $L^1\sigma^2(I_{(1,2)}+I_{(2,1)})=x\,\Delta W_1\Delta W_2$ e **l'area di Lévy si cancella**.
- Schema: $X_{n+1}=X_n\big[1-\tfrac{\Delta t}2+\Delta W_1+\Delta W_2+\tfrac{\Delta W_1^2-\Delta t}{2}+\tfrac{\Delta W_2^2-\Delta t}{2}+\Delta W_1\Delta W_2\big]$.
- Soluzione esatta: $X_t=\exp\big((-\tfrac12-\tfrac12-\tfrac12)t+W_1+W_2\big)=e^{-3t/2+W_1+W_2}$.

## Risultati
![](figures/milstein_commutative.png)

Milstein **1.03**, EM 0.57 (per confronto).
