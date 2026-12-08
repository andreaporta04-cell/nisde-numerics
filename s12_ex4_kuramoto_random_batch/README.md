# Series 12 – Ex. 4 · Modello di Kuramoto: Euler–Maruyama contro Random Batch

**Lezione 14** (Random Batch Method, Jin–Li–Liu 2020).

## Testo
$d\theta^i=\frac\kappa M\sum_j\sin(\theta^j-\theta^i)dt+\sigma_0dW^i$.
1) McKean–Vlasov associata, EM, drift in $O(M)$ con $C(\theta)$ e $S(\theta)$. 2) Random batch: generare le batch con una permutazione, mostrare che la forza RB è non distorta, cosa succede per $p=M$. 3) Convergenza forte di EM e RB ($M=32$, $p=4$, $\kappa=2$, $\sigma_0=0.5$, riferimento EM con $\Delta t=2^{-11}$). 4) Ordine dell'errore di batch.

## Idea
**1)** Il limite è $d\theta=\kappa\int\sin(y-\theta)\mu_t(dy)\,dt+\sigma_0dW$ con $\mu_t=\mathcal L(\theta_t)$. Il nucleo $\sin$ è Lipschitz e limitato, quindi valgono (H1)–(H2).
Il **trucco $O(M)$**: $\sin(\theta^j-\theta^i)=\sin\theta^j\cos\theta^i-\cos\theta^j\sin\theta^i$, quindi
$\frac1M\sum_j\sin(\theta^j-\theta^i)=S\cos\theta^i-C\sin\theta^i$. Basta calcolare due medie per passo.

**2)** Batch: si prende una permutazione uniforme e si tagliano blocchi consecutivi di lunghezza $p$. Per $j\ne i$, $\mathbb P(j\in\mathcal C(i))=\frac{p-1}{M-1}$, quindi
$\mathbb E_{\mathcal C}[F^{RB}_i]=\frac{\kappa(M-1)}{M(p-1)}\sum_{j\ne i}\frac{p-1}{M-1}\sin(\theta^j-\theta^i)=F_i$: la forza RB **non è distorta**. Con $p=M$ c'è una sola batch e si ritrova EM esatto.

**3–4) Perché RB ha ordine 1/2:** a ogni passo la forza RB è $F+\varepsilon_n$ con $\mathbb E[\varepsilon_n|\mathcal F_n]=0$ e $\varepsilon_n$ limitato. L'errore accumulato $\sum_n\varepsilon_n\Delta t$ è una **martingala**, quindi le varianze si sommano:
$\mathbb E|\cdot|^2\approx N\Delta t^2=T\Delta t$, cioè RMS $\sim\sqrt{\Delta t}$. Nella dimostrazione si condiziona sul passato, si usa la non distorsione per eliminare il termine incrociato e poi Grönwall discreto.

**Perché qui RB non conviene:** per Kuramoto il drift esatto costa già $O(M)$ grazie a $C$ e $S$, quindi RB non fa risparmiare nulla e in più peggiora l'ordine da 1 a 1/2. RB è utile quando il nucleo non si fattorizza e il costo diretto è $O(M^2)$.

## Risultati
![](figures/kuramoto_rb.png)

| errore | pendenza | ordine atteso |
|---|---|---|
| $E_{EM}$ (EM contro riferimento) | **0.99** | 1 (rumore additivo) |
| $E_{RB}$ (RB contro riferimento) | **0.50** | 1/2 |
| $E_{batch}$ (RB contro EM) | **0.50** | 1/2 |

Controllo della non distorsione: la media della forza RB su 400 partizioni differisce dalla forza esatta di $5.5\cdot10^{-3}$ (rumore MC, $|F|\le0.46$).
