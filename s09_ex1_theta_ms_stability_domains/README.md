# Series 9 – Ex. 1 · Dominio di stabilità in media quadratica del θ-metodo

**Lezione 11** (stabilità asintotica e in media quadratica).

## Testo
θ-metodo stocastico per l'equazione test $dX = \lambda X\,dt + \mu X\,dW$ con passo $h$.
Calcolare il dominio
$S_\theta=\{(p,q): p=h\lambda,\ q=\sqrt h\mu,\ \lim_n \mathbb E[X_n^2]=0\}$,
disegnarlo per $\theta=0,\tfrac12,1$ negli assi $x=h\lambda$, $y=h\mu^2$. Trovare la condizione su $h$ e confrontare con il dominio $S$ dell'SDE esatta.

## Idea
Lo schema è **lineare**: $X_{n+1} = \dfrac{1+(1-\theta)p+\mu\Delta W_n}{1-\theta p}\,X_n$.
Siccome $\Delta W_n$ è indipendente da $X_n$, il secondo momento si propaga con un **fattore deterministico**:
$$
\mathbb E[X_{n+1}^2] = r_\theta\,\mathbb E[X_n^2],\qquad
r_\theta=\frac{(1+(1-\theta)p)^2+q^2}{(1-\theta p)^2}.
$$
Quindi $\mathbb E[X_n^2]=r_\theta^n\,\mathbb E[X_0^2]\to0 \iff r_\theta<1 \iff 2p+(1-2\theta)p^2+q^2<0$.

Per l'SDE esatta $\mathbb E[X_t^2]=X_0^2e^{(2\lambda+\mu^2)t}$, quindi $S=\{2p+q^2<0\}$ (retta $y=-2x$).

Il termine $(1-2\theta)p^2$ decide tutto:
- $\theta<\tfrac12$: il termine è positivo, quindi $S_\theta\subset S$ e serve $h<\dfrac{-(2\lambda+\mu^2)}{(1-2\theta)\lambda^2}$;
- $\theta=\tfrac12$: $S_\theta=S$, cioè lo schema riproduce **esattamente** la stabilità dell'SDE;
- $\theta>\tfrac12$: $S_\theta\supset S$, stabile per ogni $h$. Attenzione però: per $\theta=1$ il dominio contiene anche punti con $\lambda>0$ (vedi la parte destra del grafico, $p>2$). Lo schema "stabilizza" un'SDE instabile (*over-damping*).

## Risultati
![](figures/stability_domains.png)

Con $\lambda=-1.1,\ \mu=1$: per $\theta=0$ serve $h<0.9917$, per $\theta=0.25$ serve $h<1.98$, per $\theta\ge\tfrac12$ va bene ogni $h$.

**iv)** Dalla stabilità in media quadratica segue la convergenza in probabilità per Markov:
$\mathbb P(|X_n|\ge\varepsilon)\le \mathbb E[X_n^2]/\varepsilon^2\to0$.
