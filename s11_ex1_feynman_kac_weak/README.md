# Series 11 – Ex. 1 · PDE parabolica con reazione e forzante via Feynman–Kac + EM

**Lezione 13** (parte finale: approssimazione di PDE paraboliche tramite SDE). Codice del prof: `time_discretization_17.m`.

## Testo
$\partial_t u+\theta(\mu-x)\partial_x u+\tfrac12\sigma^2\partial_{xx}u-c\,u+f=0$ su $[0,T)$, con $u(T,x)=\varphi(x)$, $X$ di Ornstein–Uhlenbeck.
Si ha $u(t,x)=\mathbb E[\varphi(X_T)Y_T+Z_T]$, dove $dY=-c(X)Y\,ds$ con $Y_t=1$ e $dZ=f(s,X)Y\,ds$ con $Z_t=0$.

## Idea
- **Perché $Y$ e $Z$?** Il termine di reazione $-cu$ fa "morire" la massa lungo il cammino con tasso $c$, cioè $Y_s=e^{-\int_t^s c}$. La forzante $f$ si accumula lungo il cammino, pesata da quanto è sopravvissuto: $Z_T=\int_t^T fY$. Così il problema diventa calcolare **un'attesa di un sistema di SDE aumentato** in $\mathbb R^3$, e qualunque schema debole va bene.
- Il costo cresce **linearmente** con la dimensione $d$ (niente maledizione della dimensionalità), ma si ottiene $u$ in **un solo punto** $(t,x)$.

**1)** Con $c=1$, $f=0$, $\varphi=\cos$: $u=e^{-(T-t)}\mathbb E[\cos X_T^{t,x}]$. Siccome $X_T\sim\mathcal N(m,v)$ con
$m=\mu+(x-\mu)e^{-\theta(T-t)}$ e $v=\frac{\sigma^2}{2\theta}(1-e^{-2\theta(T-t)})$, e $\mathbb E\cos X=\cos(m)e^{-v/2}$:
$$u(t,x)=e^{-(T-t)}\cos\!\big(\mu+(x-\mu)e^{-\theta(T-t)}\big)\,\exp\!\Big(-\tfrac{\sigma^2}{4\theta}\big(1-e^{-2\theta(T-t)}\big)\Big).$$

**2)** $u(t,x)=\mathbb E\Big[X_T^2e^{-\int_t^T\cos^2X_s\,ds}+\int_t^T f(s,X_s)e^{-\int_t^s\cos^2X_r\,dr}ds\Big]$.

**3)** Si applica EM a tutto il sistema $(X,Y,Z)$, valutando **tutti** i membri destri nei valori vecchi, e si stima $u(0,1)$ con il test $\phi(x,y,z)=x^2y+z$. La soluzione esatta è $u=e^{T-t}x^2$.

## Risultati
![](figures/feynman_kac_weak.png)

Pendenza osservata **1.12**, quindi ordine debole 1, con $M=4\cdot10^5$ (errore standard $1.2\cdot10^{-3}$). L'ultimo punto ($\Delta t=2^{-10}$) è già al livello del rumore MC.
