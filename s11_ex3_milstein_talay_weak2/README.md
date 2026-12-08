# Series 11 – Ex. 3 · Schemi di ordine debole 2: Milstein–Talay e derivative-free

**Lezione 13.** Codici del prof: `time_discretization_09.m` e `time_discretization_09_affine.m`.

## Testo
$f(x)=\lambda x+c$, $g(x)=\mu x$ con $\lambda=2$, $\mu=0.1$, $c=1$, $X_0=1$, $T=1$ e $\phi(x)=x$.
Trovare $\mathbb E X_T$ e verificare l'ordine debole 2 dello schema (3.2), con incrementi browniani e integrali iterati, e dello schema derivative-free (3.3), con $\chi_n=\sqrt h\,\xi_n$ dove $\xi_n\in\{-\sqrt3,0,\sqrt3\}$ con probabilità $\{\tfrac16,\tfrac23,\tfrac16\}$.

## Idea
- **Valore esatto:** prendendo l'attesa, $\frac{d}{dt}\mathbb E X=\lambda\mathbb E X+c$, quindi $\mathbb E X_T=e^{\lambda T}X_0+\frac c\lambda(e^{\lambda T}-1)$.
- **Perché ordine 2:** lo schema contiene tutti i termini dell'Itô–Taylor fino a quelli il cui **valore atteso** è $O(h^2)$:
$L^0f\,\frac{h^2}{2}$, $L^1f\,I_{(1,0)}$, $L^0g\,I_{(0,1)}$, $L^1g\,I_{(1,1)}$. L'errore locale debole è $O(h^3)$, quindi quello globale è $O(h^2)$.
- **Simulare $I_{(1,0)}$:** $(\Delta W,I_{(1,0)})$ sono congiuntamente gaussiani, con $\mathrm{Var}\,I_{(1,0)}=h^3/3$ e $\mathrm{Cov}=h^2/2$. Quindi
$I_{(1,0)}=\tfrac h2\Delta W+\sqrt{h^3/12}\,\eta$ con $\eta\sim\mathcal N(0,1)$ indipendente, e $I_{(0,1)}=h\Delta W-I_{(1,0)}$.
- **Derivative-free:** le derivate sono sostituite da differenze finite nei punti di supporto $Z_1$, $Z_2^\pm$. La v.a. a 3 punti ha gli stessi momenti della gaussiana fino al **5°** ($\mathbb E\xi^4=3$), e per l'ordine 2 serve proprio questo.
- **Medie esatte:** per $f$ affine e $g$ lineare tutti i termini stocastici hanno media nulla, quindi per entrambi gli schemi
$\mathbb E X_{n+1}=\mathbb E X_n+(\lambda\mathbb E X_n+c)\big(h+\lambda\tfrac{h^2}{2}\big)$, cioè Taylor al secondo ordine di $e^{\lambda h}$.

## Risultati
![](figures/milstein_talay_weak2.png)

Pendenze su $h=2^{-1}..2^{-5}$: Milstein–Talay 1.78, derivative-free 1.75, media esatta 1.75. **Non è un errore:** con $\lambda h$ fino a 1 siamo nel regime pre-asintotico (il resto di $e^{\lambda h}$ pesa). Sugli ultimi 3 punti la pendenza sale a ≈ 1.9 (rapporti successivi 1.86 → 1.93) e tende a 2.
