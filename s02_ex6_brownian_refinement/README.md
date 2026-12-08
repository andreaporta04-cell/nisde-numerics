# Series 2 – Ex. 6 · Raffinare un cammino browniano

**Lezione 2.** Codice del prof: `refinement.m`. È lo strumento per aggiungere punti a un cammino **già simulato**, per esempio per confrontare griglie diverse sullo stesso cammino.

## Testo
1) $W(t_{i+\frac12})=\tfrac12(W_i+W_{i+1})+Y$ con $Y\sim\mathcal N(0,\tfrac14\Delta t)$ indipendente. 2) Generalizzare a $t_i+\alpha\Delta t$. 3) $W$ su $[0,4]$ con 101 punti, raffinato a 201 punti per $\alpha=\tfrac14,\tfrac12,\tfrac34$.

## Idea
Condizionato agli estremi, il moto browniano su $[t_i,t_{i+1}]$ è un **Brownian bridge**. Quindi
$$W(t_i+\alpha h)=(1-\alpha)W_i+\alpha W_{i+1}+Y,\qquad Y\sim\mathcal N\big(0,\ \alpha(1-\alpha)h\big).$$
Verifica: i due nuovi incrementi hanno varianze $\alpha h$ e $(1-\alpha)h$ e covarianza 0. Infatti, con $\Delta=W_{i+1}-W_i$, si ha $\mathrm{Cov}(\alpha\Delta+Y,(1-\alpha)\Delta-Y)=\alpha(1-\alpha)h-\alpha(1-\alpha)h=0$.

## Risultati
![](figures/refinement.png)

Il controllo statistico su $2\cdot10^4$ cammini riproduce esattamente varianze $\alpha h$ e $(1-\alpha)h$, con covarianza ~$10^{-5}$.
