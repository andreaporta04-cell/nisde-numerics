# Series 7 – Ex. 5 · θ-metodo per OU: stabilità e preservazione della legge stazionaria

**Lezioni 7 e 11.** Codice del prof: `Exercise3.m` (Series 7).

## Testo
$dX=-bXdt+\sigma dW$ con $b=1/\varepsilon$ e $\sigma=\sqrt{2/\varepsilon}$, quindi la legge limite è $\mathcal N(0,\sigma^2/2b)=\mathcal N(0,1)$.
iii) Cammini con $\theta=0,\tfrac12,1$ e $N=2^2,2^4,2^6$: con $\theta=0$ e $\Delta t$ grande è instabile. iv) Istogrammi di $X_N$ ($N=2^6$) per $\varepsilon=1/20,1/40,1/60$: solo $\theta=\tfrac12$ preserva $\mathcal N(0,1)$. v) Legge limite per $N\to\infty$ con $\Delta t$ fisso.

## Idea
Lo schema è un AR(1): $X_{n+1}=\alpha X_n+\beta\Delta W_n$ con $\alpha=\frac{1-(1-\theta)bh}{1+\theta bh}$ e $\beta=\frac{\sigma}{1+\theta bh}$.
- Converge a una legge limite se e solo se $|\alpha|<1$. Per $\theta\ge\tfrac12$ è sempre vero; per $\theta<\tfrac12$ serve $h<\frac{2}{(1-2\theta)b}$ (per EM $h<2\varepsilon$).
- La legge limite è $\mathcal N(0,v_\infty)$ con $v_\infty=\frac{\beta^2h}{1-\alpha^2}=\dfrac{\sigma^2}{b\,(2+(2\theta-1)bh)}$.
- $v_\infty=\sigma^2/(2b)$ **per ogni $h$** se e solo se $\theta=\tfrac12$. Con $\theta=0$ la varianza è sovrastimata, con $\theta=1$ è sottostimata, e l'errore cresce con $bh$, cioè quando $\varepsilon$ è piccolo (problema stiff).

## Risultati
![](figures/theta_paths.png)
![](figures/theta_densities.png)

| θ | ε=1/20 (bh=0.31) | ε=1/40 (0.63) | ε=1/60 (0.94) |
|---|---|---|---|
| 0 | var 1.19 (teoria 1.185) | 1.49 (1.455) | 1.88 (1.882) |
| 1/2 | **1.01 (1.000)** | **1.01 (1.000)** | **1.02 (1.000)** |
| 1 | 0.88 (0.865) | 0.75 (0.762) | 0.70 (0.681) |
