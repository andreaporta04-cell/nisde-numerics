# Series 7 – Ex. 2 · Milstein e Milstein derivative-free

**Lezione 9.** Codice del prof: `time_discretization_07.m`.

## Testo
$dX=-\tfrac12a^2Xdt+a\sqrt{1-X^2}dW$. i) Verificare che $X_t=\sin(aW_t+\arcsin X_0)$ (prima di toccare $\pm1$). ii) Schema di Milstein e versione derivative-free con $\sigma'(X_n)\approx\frac{\sigma(Z_n)-\sigma(X_n)}{\sigma(X_n)\sqrt{\Delta t}}$, usando come punti di supporto $\hat Z_n=X_n+b\Delta t+\sigma\sqrt{\Delta t}$ oppure $\tilde Z_n=X_n+\sigma\sqrt{\Delta t}$. iii) Ordine forte 1 con $a=0.5$, $X_0=0$, $T=0.5$.

## Idea
- **i)** Itô su $u(w)=\sin(aw+c)$: $du=a\cos(\cdot)dW-\tfrac{a^2}{2}\sin(\cdot)dt$, e $\cos(aW+c)=\sqrt{1-X^2}$ finché $aW+c\in(-\pi/2,\pi/2)$.
- **ii)** $\sigma\sigma'=a\sqrt{1-x^2}\cdot\frac{-ax}{\sqrt{1-x^2}}=-a^2x$, quindi Milstein diventa
$X_{n+1}=X_n-\tfrac{a^2}{2}X_n\Delta t+a\sqrt{1-X_n^2}\Delta W_n-\tfrac{a^2}{2}X_n(\Delta W_n^2-\Delta t)$.
- **Derivative-free:** $\sigma(Z)-\sigma(X)=\sigma'(X)\sigma(X)\sqrt{\Delta t}+O(\Delta t)$, quindi dividendo per $\sqrt{\Delta t}$ si ottiene $\sigma\sigma'+O(\sqrt{\Delta t})$. Questo errore moltiplica $(\Delta W^2-\Delta t)=O(\Delta t)$, quindi è $O(\Delta t^{3/2})$ localmente e l'ordine forte 1 si conserva. Il termine $b\Delta t$ in $\hat Z$ non cambia l'ordine.

## Risultati
![](figures/milstein_df.png)

Milstein 0.94, DF con $\hat Z$ 0.96, DF con $\tilde Z$ 0.96. Hanno tutti ordine 1, e le versioni DF hanno una costante leggermente più grande (~15%). **Differenza tra i tre schemi:** praticamente nessuna in ordine; il DF evita di calcolare $\sigma'$, che qui è singolare in $x=\pm1$.
