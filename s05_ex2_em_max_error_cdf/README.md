# Series 5 – Ex. 2 · L'ordine forte 1/2 di EM è ottimale: legge limite di $Z_N$

**Lezioni 7–8.**

## Testo
GBM con $X_0=1$, $\mu=2$, $\sigma=1$, $T=1$. 1) Su un solo cammino, $\max_n|X_{t_n}-Y_n|$ in funzione di $\sqrt{\Delta t}$. 2) CDF empirica di $Z_N=\max_n|X_{t_n}-Y_n|/\sqrt{\Delta t}$ per $N=100$ e $1000$ con $M=1000$: converge a una legge limite? 3) Cosa succede con $\Delta t^\alpha$ e $\alpha<\tfrac12$?

## Idea
- Se l'errore è **esattamente** di ordine $\sqrt{\Delta t}$, allora $Z_N=O(1)$ e la sua legge si stabilizza: le CDF per $N=100$ e $N=1000$ quasi coincidono. È la prova numerica che l'ordine 1/2 è ottimale (non è solo una maggiorazione).
- Per $\alpha<\tfrac12$: $Z^\alpha_N=Z_N\Delta t^{1/2-\alpha}\to0$, quindi la CDF si schiaccia verso un gradino in 0. È coerente: dividendo per una potenza troppo piccola l'errore "sparisce".

## Risultati
![](figures/single_path.png)
![](figures/cdf_ZN.png)

Mediana di $Z_N$: 2.93 per $N=100$ e 3.21 per $N=1000$ (legge stabile). Mediana di $Z^{1/4}_N$: 0.93 e poi 0.57, che va a 0.
