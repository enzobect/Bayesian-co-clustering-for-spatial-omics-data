# Risultati della run finale (sweep su β), 18/12/2026

Log completo: `logs/final_2026-12-18_16-55-36.log`. Tabelle in [`../posterior_loss_final/`](../posterior_loss_final/), figure in [`../figures_final/`](../figures_final/).

## In breve

- **Nessun valore di β converge.** Le 4 catene di ogni β si fermano ciascuna su una partizione diversa entro le prime ~100 iterazioni e non si spostano più.
  - Concordanza tra catene (ARI) di 0,47-0,64.
  - R-hat mediano di μ tra 21 e 74, nessun blocco sotto 1,1.
- **β controlla solo quanto è compatta la mappa.** La frazione di vicini con la stessa etichetta sale da 0,43 (β = 2) a 0,68 (β = 33).
- **Il numero di cluster di spot non viene stimato.** È sempre al limite R = 20 imposto dal modello.
- **β non migliora l'adattamento ai dati.** Il Moran's I dei residui resta circa 0,30-0,33 per tutti i β, contro 0,70 sui dati.
- **Le diagnostiche non permettono di scegliere β.** Si può scegliere solo per interpretabilità.
- **Il problema principale è che le catene restano bloccate, non il valore di β.**

## Impostazioni

| | |
|---|---|
| Dati | Visium HD, tessuto umano di carcinoma ovarico: 124.504 bin esagonali × 500 geni (top per varianza), log1p + centratura globale |
| Modello | co-clustering normale con prior NIG (μ₀ = 0, λ = 1, α₀ = 1, β₀ = 1), Potts sugli spot (6 vicini), multinomiale sui geni, shrinkage horseshoe |
| Limiti dei cluster | R = 20 cluster di spot, K = 20 cluster di geni |
| β | 2, 5, 10, 20, 33 (β critico della sola prior, Potts a 20 stati sul reticolo triangolare: 1,1) |
| Catene | 4 per β, 3000 iterazioni, sampler GPU (RTX 4060) |
| Post-processing | burn-in 50%, thin 10 (150 campioni per catena), SALSO (perdita VI) e relabelling |

**Tempi:**
- sampler: 53 min in totale (16:55 → 17:48);
- colormap per ogni catena: 67 min;
- colormap per le catene unite: 1 h 44 min;
- caterpillar, beta_sweep e convergence: circa 2 min;
- totale: 3 h 45 min.

## 1. Convergenza tra catene

Fonte: `convergence_summary.csv` e [`convergence_vs_beta.png`](../figures_final/convergence_vs_beta.png).

| β | ARI spot (media / min) | ARI geni (media / min) | blocchi | R-hat μ (mediana / max) | R-hat < 1,1 |
|---|---|---|---|---|---|
| 2 | 0,60 / 0,49 | 0,65 / 0,56 | 266 | 48 / 233 | 0% |
| 5 | 0,62 / 0,53 | 0,59 / 0,52 | 240 | 54 / 266 | 0% |
| 10 | 0,64 / 0,54 | 0,53 / 0,44 | 260 | 74 / 596 | 0% |
| 20 | 0,61 / 0,54 | 0,56 / 0,51 | 260 | 21 / 198 | 0% |
| 33 | 0,47 / 0,42 | 0,65 / 0,60 | 280 | 60 / 462 | 0% |

**Cosa si vede nei caterpillar** (`states_beta*_merged_caterpillars.png`):
- μ, σ² e le dimensioni dei blocchi si stabilizzano subito, ma ogni catena su valori diversi.
- Ci sono solo pochi salti a scalino. Per esempio, nella catena 3 di β = 20 un cluster di geni si svuota verso l'iterazione 300 e si riempie di nuovo verso la 1600. È l'unica catena con una perdita VI non trascurabile: 0,58 sugli spot e 0,22 sui geni.

**Interpretazione:**
- Gli R-hat enormi vengono da modi diversi tra le catene, non da poche iterazioni.
- Con β = 33 la concordanza sugli spot peggiora: un Potts più forte rende ancora più difficile uscire dalla soluzione in cui una catena si ferma.
- Lo sweep di prova precedente (3000 iterazioni) aveva dato valori analoghi: R-hat 20-600, ARI 0,47-0,64. Aumentare le iterazioni o il numero di catene non risolve il problema.

## 2. Effetto di β

Fonte: `beta_summary.csv` e [`beta_sweep.png`](../figures_final/beta_sweep.png). I valori sono mediane delle 4 catene.

| β | cluster spot (SALSO) | cluster geni (SALSO) | perdita VI spot in una catena | vicini con la stessa etichetta |
|---|---|---|---|---|
| 2 | 19,5 | 16,5 | 0,18 | 0,43 |
| 5 | 20 | 14 | 0,17 | 0,47 |
| 10 | 20 | 17 | 0,14 | 0,53 |
| 20 | 20 | 15,5 | 0,14 | 0,62 |
| 33 | 20 | 17 | 0,08 | 0,68 |

**Spot:**
- Il numero di cluster è sempre al limite R = 20. SALSO avverte che `maxNClusters` vincola la scelta, quindi il numero di cluster di spot è fissato da R.
- Anche con β = 33, cioè 30 volte il β critico, solo il 68% dei vicini ha la stessa etichetta. Con 500 geni per spot la verosimiglianza pesa molto più del termine di Potts, che vale al massimo 6β.

**Geni e partizioni:**
- I cluster di geni sono tra 13 e 18 su K = 20 e variano più tra catene che tra valori di β.
- Dentro una catena la partizione dei geni è ferma: la perdita VI è circa 0 in 17 catene su 20.
- SALSO e relabelling coincidono su ogni catena singola, con ARI ≥ 0,99, perché le catene non si muovono.

## 3. Catene unite ("merged")

| β | cluster spot | perdita VI spot | perdita VI geni | ARI SALSO vs relabel (spot) |
|---|---|---|---|---|
| 2 | 19 | 1,31 | 0,94 | 0,79 |
| 5 | 19 | 1,23 | 1,02 | 0,88 |
| 10 | 20 | 1,25 | 1,32 | 0,82 |
| 20 | 18 | 1,40 | 1,18 | 0,92 |
| 33 | 12 | 1,92 | 0,91 | 0,58 |

- La perdita VI delle catene unite (1,2-1,9) è circa 10 volte quella di una catena singola: unire le catene mescola soluzioni diverse.
- Queste stime vanno usate per mostrare quanto le catene sono diverse tra loro, non come stima della partizione. Come risultati vanno presentate le catene singole.

## 4. Diagnostiche del modello

**Moran's I dei geni** (`gene_moran.csv`):
- Tutti i 500 geni hanno una forte autocorrelazione spaziale. Il più alto è IFI6 con I = 0,86, seguito da B2M, BST2, MMP11, CFB, COL11A1, MSLN, LY6E, CD74 e IFI27, tutti con I ≈ 0,84-0,86.
- I valori sono un po' più alti sui dati trasformati che sui conteggi grezzi.

**Residui** (merged, per β):

| β | Moran's I dei residui (mediana tra geni) | curtosi in eccesso (mediana tra blocchi) |
|---|---|---|
| 2 | 0,300 | 0,34 |
| 5 | 0,311 | 0,29 |
| 10 | 0,311 | 0,16 |
| 20 | 0,313 | 0,24 |
| 33 | 0,325 | 0,17 |

- La struttura a blocchi riduce il Moran's I da 0,70 (dati) a 0,30, ma β non aggiunge nulla: il residuo sale leggermente con β.
- Dentro i cluster di spot resta autocorrelazione: nella catena 1 di β = 10 la mediana è 0,17 e il 66% delle coppie gene × cluster ha I > 0,1.

**Normalità dei blocchi** (esempio: catena 1 di β = 10):
- La curtosi in eccesso mediana è 0,26 e l'asimmetria 0,16.
- Però il 21% dei blocchi ha |curtosi| > 1 e il 23% ha |asimmetria| > 1.
- I QQ plot sono a gradini, perché i dati sono log1p di conteggi interi, e hanno una coda sinistra pesante dovuta agli zeri.

**Posterior dei blocchi** (stessa catena):
- La sd a posteriori di μ è circa 0,001 e solo 2 intervalli al 95% su 340 contengono lo 0. È un'incertezza condizionata a una partizione ferma, con centinaia di migliaia di valori per blocco, e sottostima molto l'incertezza reale, che è quella tra catene.
- Lo shrinkage horseshoe non ha effetto: tutti i pesi sono ≤ 0,17, quasi tutti circa 1e-6. Con blocchi così grandi la prior non sposta μ.

**Profondità di sequenziamento** (heatmap `block_means`):
- Alcuni cluster di spot (3, 9 e 12 nella catena 1 di β = 10) sono bassi su tutti i gruppi di geni, con μ ≈ -1,2. Dopo la centratura globale uno 0 vale circa -1,29.
- Probabilmente questi cluster separano gli spot con pochi conteggi più che tipi di tessuto, perché i dati non sono normalizzati per spot.

## Conclusioni e prossimi passi

1. **Scelta di β.** Le diagnostiche non permettono di sceglierlo, perché tutti i β danno lo stesso adattamento ai dati. Lo si può fissare per interpretabilità della mappa, oppure metterci una prior. Quest'ultima strada è complicata, perché la costante di normalizzazione del modello di Potts non è calcolabile.
2. **Il problema è il mixing.** Proposte:
   - mosse split-merge sui cluster;
   - catene parallele a temperature diverse (tempering);
   - inizializzare tutte le catene da una stessa partizione (per esempio k-means) per vedere se restano vicine.
3. **Normalizzazione per spot.** La centratura per spot (`"centering": "spot"`) o una normalizzazione per numero di conteggi toglierebbe i cluster dovuti alla profondità di sequenziamento.
4. **R = 20 è troppo basso o va motivato.** Con 124.504 spot la verosimiglianza userebbe sempre più cluster.
5. **Nel report:**
   - presentare le catene singole e descrivere l'incertezza come variabilità tra catene;
   - dichiarare che l'incertezza dentro una catena è sottostimata.
