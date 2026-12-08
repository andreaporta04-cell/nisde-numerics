# Series 8 – Ex. 4 · Langevin in $\mathbb R^{10}$: Euler implicito contro tamed

**Lezione 10.**

## Testo
$dX=(X-\|X\|^2X)dt+dW$ in $\mathbb R^d$ con $d=10$, $X_0=0$, $T=1$. Drift superlineare e non globalmente Lipschitz. Confrontare Euler implicito (con Newton) e tamed Euler, usando come riferimento tamed Euler con $N_{ref}=2^{13}$ e $M=5000$.

## Idea
- $\|b(x)\|/\|x\|=|1-\|x\|^2|\to\infty$. Non è Lipschitz perché $Db(x)=(1-\|x\|^2)I-2xx^\top$ non è limitata.
- **Newton in $\mathbb R^d$:** $F(z)=z-\Delta t\,b(z)-(Y_n+\Delta W_n)$, $J=I-\Delta t\,Db(z)$, e si risolve $J\,\delta=F$ per ogni cammino (in modo vettorizzato con `np.linalg.solve` su un array $(M,d,d)$).
- **Rumore additivo:** la correzione di Milstein è nulla, quindi entrambi gli schemi hanno **ordine forte 1**.
- **Nota implementativa:** salvare tutti gli incrementi richiederebbe $M\cdot N_{ref}\cdot d\cdot8$ byte = 3.3 GB. Per questo gli incrementi fini si generano al volo e si accumulano per ogni griglia grossa (stesso cammino, come nei codici del prof).

## Risultati
![](figures/langevin10d.png)

Implicito **0.97**, tamed **1.04**: entrambi ordine 1, con l'implicito un po' più accurato.
