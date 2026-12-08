# Series 6 – Ex. 2 · Tempi di uscita via Feynman–Kac: controllo Monte Carlo

**Lezione 6.** Illustrazione numerica di un esercizio teorico.

## Testo
1) Se $Lu=-1$ in $D$ e $u|_{\partial D}=0$, allora $u(x)=\mathbb E^x\tau$. 2) $\mathbb E\tau$ per un BM in $(-1,1)$. 3) $dX=\sigma(X)dB$ su $(0,1)$: $\mathbb P(X_\tau=1)$.

## Idea
- 2) $\tfrac12u''=-1$ con $u(\pm1)=0$ dà $u(x)=1-x^2$, quindi $\mathbb E^0\tau=1$.
- 3) $Lu=\tfrac12\sigma^2u''=0$ con $u(0)=0$, $u(1)=1$ dà $u(x)=x$ **qualunque sia $\sigma>0$** (basta che $X$ sia una martingala che esce).
- **Lezione numerica:** controllare l'uscita solo sulla griglia la fa scoprire **in ritardo** (il cammino può uscire e rientrare tra due passi). Per questo il bias è $O(\sqrt{\Delta t})$ e non $O(\Delta t)$.

## Risultati
![](figures/exit_time_bias.png)

$\mathbb E\tau$ va da 1.32 ($\Delta t=2^{-4}$) a 1.036 ($\Delta t=2^{-10}$), con pendenza **0.53**, cioè $\sqrt{\Delta t}$. $\mathbb P(X_\tau=1)$ con $\sigma=1+x^2$: 0.205, 0.494, 0.783 per $x=0.2,0.5,0.8$, contro i valori esatti $x$.
