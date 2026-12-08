# Series 8 – Ex. 3 · Euler implicito, Euler tamed e Milstein tamed per $dX=-X^5dt+XdW$

**Lezione 10.**

## Testo
2) Verificare la monotonia, $(x-y)(b(x)-b(y))\le C|x-y|^2$, e le condizioni di Lipschitz locale. 3) Scrivere i tre schemi. 4) Errore RMS a $T=1$ con $M=5000$ e riferimento Milstein tamed con $N_{ref}=2^{13}$, per $N=2^4..2^9$.

## Idea
- **Monotonia:** $(x-y)(-x^5+y^5)=-(x-y)^2(x^4+x^3y+x^2y^2+xy^3+y^4)\le0$, perché il fattore $x^4+\dots+y^4\ge0$ (è $\frac{x^5-y^5}{x-y}$, crescente). Quindi $C_{mon}=0$: il drift è *one-sided Lipschitz*, anche se non è globalmente Lipschitz.
- **Implicito:** a ogni passo si risolve $y+\Delta t\,y^5=Y_n+Y_n\Delta W_n$. $F'(y)=1+5\Delta t y^4>0$, quindi $F$ è strettamente crescente, la radice è unica e Newton converge.
- **Tamed:** $\tilde b=\frac{b}{1+\Delta t|b|}$ ha $|\Delta t\,\tilde b|\le1$, quindi il passo di drift non può più "scavalcare". È esplicito ed economico.
- **Tamed Milstein:** si aggiunge $\tfrac12\sigma\sigma'(\Delta W^2-\Delta t)$ con $\sigma\sigma'=x$, e si ottiene ordine 1.

## Risultati
![](figures/implicit_tamed.png)

Implicito 0.56, tamed Euler 0.63, entrambi ordine 1/2 (pre-asintotico un po' sopra); tamed Milstein **1.10**, ordine 1.
