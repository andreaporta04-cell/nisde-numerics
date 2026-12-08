# Series 9 – Ex. 4 · Stabilità del θ-metodo debole (incrementi a due punti)

**Lezioni 11–12.**

## Testo
$Y_{n+1}=Y_n+\theta\mu Y_{n+1}\Delta t+(1-\theta)\mu Y_n\Delta t+\sigma Y_n\widehat{\Delta W}_n$, con $\mathbb P(\widehat{\Delta W}_n=\pm\sqrt{\Delta t})=\tfrac12$.
Studiare la stabilità in media quadratica e quella asintotica.

## Idea
Si riscrive lo schema come $Y_{n+1}=(a+bV_n)Y_n$, con $V_n=\pm1$ e
$a=\dfrac{1+(1-\theta)\mu\Delta t}{1-\theta\mu\Delta t}$, $b=\dfrac{\sigma\sqrt{\Delta t}}{1-\theta\mu\Delta t}$.

- **Media quadratica:** $\mathbb E[Y_{n+1}^2]=(a^2+b^2)\mathbb E[Y_n^2]$, quindi la condizione è $a^2+b^2<1$. È la **stessa** del θ-metodo gaussiano, perché contano solo $\mathbb E V=0$ e $\mathbb E V^2=1$.
- **Asintotica (quasi certa):** $\log|Y_n|=\log|Y_0|+\sum_k\log|a+bV_k|$. Per la legge dei grandi numeri $\frac1n\log|Y_n|\to\mathbb E\log|a+bV|=\tfrac12\log|a^2-b^2|$, quindi la condizione è $|a^2-b^2|<1$.

Siccome $|a^2-b^2|\le a^2+b^2$, **la stabilità in media quadratica implica quella asintotica**, ma non viceversa.

## Risultati
![](figures/weak_theta_stability.png)

In blu il dominio in media quadratica, in arancione quello asintotico, che lo contiene.
Controllo numerico con $\theta=0$, $\mu\Delta t=-0.2$, $\sigma^2\Delta t=0.5$: si ha $a^2+b^2=1.14$ (instabile in media quadratica), ma $\tfrac12\log|a^2-b^2|=-0.983$ e la stima MC di $\frac1n\log|Y_n|$ è $-0.980$ (asintoticamente stabile).
