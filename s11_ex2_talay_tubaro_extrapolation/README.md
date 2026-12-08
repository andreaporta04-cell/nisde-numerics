# Series 11 – Ex. 2 · Estrapolazione di Talay–Tubaro (Richardson)

**Lezione 13.** Codici del prof: `final_time_discretization_18.m` e le varianti `_no_coupling`, `_GBM`, `_option`.

## Testo
OU $dX=\theta(\mu-X)dt+\sigma dW$ e $P=\mathbb E X_T=\mu+(x_0-\mu)e^{-\theta T}$. Se vale l'espansione
$P^{EM}_{\Delta t}-P=A_1\Delta t+A_2\Delta t^2+A_3\Delta t^3+O(\Delta t^4)$:
1) estrapolazione di ordine 2 da $P_{\Delta t}$ e $P_{2\Delta t}$; 2) di ordine 3 da $P_{\Delta t}$, $P_{2\Delta t}$, $P_{4\Delta t}$; 3) verifica numerica.

## Idea
È esattamente Richardson: si combinano stime con passi diversi in modo da **cancellare i primi termini dell'errore**.
- $P_{2\Delta t}-P=2A_1\Delta t+4A_2\Delta t^2+\dots$, quindi $\boxed{P^{TT2}=2P_{\Delta t}-P_{2\Delta t}}$ (sparisce $A_1$, resta $-2A_2\Delta t^2$).
- Applicando di nuovo l'idea a $P^{TT2}_{\Delta t}$ e $P^{TT2}_{2\Delta t}$: $\dfrac{4P^{TT2}_{\Delta t}-P^{TT2}_{2\Delta t}}{3}=\boxed{\dfrac{8P_{\Delta t}-6P_{2\Delta t}+P_{4\Delta t}}{3}}$, che ha ordine 3.
- Il teorema di Talay–Tubaro garantisce che l'espansione esiste, con costanti $C_j=\mathbb E\int_0^T(B_ju)(X_t,t)\,dt$ **indipendenti da $\Delta t$**.

**Due accorgimenti numerici (il prof ci tiene):**
1. **Stesso cammino browniano** per $\Delta t$, $2\Delta t$, $4\Delta t$ (si sommano gli incrementi fini). Così gli errori MC delle tre stime sono correlati e si cancellano in parte nella combinazione lineare. Senza coupling la varianza della combinazione esplode (vedi `_no_coupling.m`).
2. Gli errori TT3 sono $\sim10^{-6}$, quindi serve $M$ enorme ($5\cdot10^7$ nel codice del prof). Qui uso $M=4\cdot10^6$ e in più le **medie esatte di EM**: per OU, $\mathbb E Y_{n+1}=\mathbb E Y_n+\theta(\mu-\mathbb E Y_n)\Delta t$ è deterministica, quindi si vedono le pendenze pulite.

## Risultati
![](figures/talay_tubaro_exact.png)
![](figures/talay_tubaro_mc.png)

| | EM | TT2 | TT3 |
|---|---|---|---|
| pendenza (medie esatte) | 1.05 | 2.19 | 3.97 (pre-asintotico, poi tende a 3) |
| pendenza (MC, $M=4\cdot10^6$) | 1.04 | ~2.7 | ~3.0, rumorosa all'ultimo punto |

A $\Delta t=2^{-5}$ l'errore TT3 esatto ($7\cdot10^{-6}$) è sotto l'errore MC: ecco perché il prof usa $5\cdot10^7$ cammini.
