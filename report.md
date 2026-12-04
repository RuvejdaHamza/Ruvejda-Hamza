# Raporti i projektit: palosja e proteinave në rrjetën HP

## Burimet dhe kufizimet e të dhënave

Ky raport mbështetet në implementimin te `src/hp_folding` dhe skedarët e
arkivuar te `results/`. CSV-ja kryesore përmban 1,200 ekzekutime të
përfunduara në 2D: 40 raste, pesë gjatësi, dhjetë përsëritje dhe tre
algoritme. Çdo ekzekutim i arkivuar përdori buxhet prej 200 vlerësimesh të
funksionit objektiv. CSV-ja u krijua përpara se të shtoheshin kolonat e reja
`eliminated_fraction`, eksplorimi i gjendjeve unike dhe shënimi i pauzave të
dyshuara; vlerat që nuk mund të rikuperohen nga këto skedarë shënohen si të
pamundura për t'u matur, jo si vlerësime.

Arkivi kryesor nuk përmban studim me disa buxhete. Ai nuk përfshin buxhetet e kërkuara 2,000, 10,000 dhe 50,000 vlerësime; prandaj nuk mund të nxirret krahasim empirik mes buxheteve nga ai grup të dhënash.

## 1. Formulimi i problemit dhe paraqitja HP në rrjetë

Sekuenca e aminoacideve shndërrohet, mbetje pas mbetjeje, në një sekuencë
binare hidrofobike-polare (`H`/`P`). Në 2D, mbetja `i` paraqitet me koordinatë
me numra të plotë `(x_i, y_i)` në rrjetën katrore. Mbetjet e njëpasnjëshme
duhet të jenë një hap rrjete larg njëra-tjetrës; prandaj një konformacion
është një ecje e radhitur që nuk vetëpritet. Paraqitja ekuivalente me varg drejtimesh ka
`N - 1` hapa për sekuencën me `N` mbetje.

Validuesi kontrollon formatin e koordinatave, gjatësinë e pritur të zinxhirit
dhe distancën Manhattan një mes koordinatave të njëpasnjëshme. Ai ndërton
gjithashtu një hartë nga koordinatat te indekset e mbetjeve. Nëse e njëjta
koordinatë shfaqet për herë të dytë, struktura ka përplasje dhe është e
pavlefshme. Dekoderi i GA-së e zbulon këtë më herët, gjatë ndërtimit të
kandidatit, duke kontrolluar çdo koordinatë të re kundrejt koordinatave të
zëna. Strukturat e pavlefshme refuzohen përpara llogaritjes së energjisë; ato
nuk marrin energji penalizuese.

Konformacionet fillestare të rastësishme ndërtohen si ecje vetëshmangëse.
Nëse një hap tenton të zërë një pikë që është përdorur, kandidati
braktiset ose propozimi refuzohet. Ky ndërtim dhe validimi garantojnë
lidhshmërinë e zinxhirit dhe parandalojnë mbivendosjen e mbetjeve.

## 2. Funksioni i energjisë

Për konformacionin e vlefshëm `S`, modeli 2D përdor:

```text
E(S) = -epsilon * C_HH(S)
```

`C_HH` është numri i çifteve të mbetjeve hidrofobike që zënë pika fqinje në
rrjetë, por nuk janë njëra pas tjetrës në sekuencë. Çdo çift numërohet vetëm
një herë. `epsilon` është pesha pozitive e kontaktit; minimizimi i energjisë
favorizon, pra, konformacione me më shumë kontakte H-H jozinxhir. Përplasja
është refuzim i fortë dhe nuk merr vlerë energjie.

Ky objektiv i përshtatet modelit të thjeshtuar HP: kap idenë se mbetjet
hidrofobike priren të grumbullohen, duke e mbajtur rregullin e vlerësimit të
vogël dhe të kuptueshëm. Megjithatë, kufizimet janë të mëdha. Të gjitha
kontaktet H-H kanë të njëjtën peshë; kontaktet P-P dhe H-P nuk kontribuojnë;
dhe modeli nuk përfshin gjeometrinë atomike, ndërveprimet specifike për
mbetjen, tretësin, efektet entropike apo kufizimet biologjike. Energji e ulët
HP nuk dëshmon se konformacioni është strukturë biologjikisht e saktë e
proteinës.

## 3. Algoritmet, parametrat dhe lëvizjet lokale

Në eksperimentin kryesor, SA përdor temperaturë fillestare `10.0`, normë
ftohjeje `0.995`, temperaturë minimale `0.0` dhe deri në 200 iteracione. GA
dhe hibridi përdorin popullatë me 20 individë, turne me madhësi 3, normë
kryqëzimi `0.8`, normë mutacioni `1/(N-1)` dhe një individ elitë. Kufiri i
gjeneratave është 200. Hibridi thërret kërkimin lokal çdo pesë gjenerata mbi
20% më të mirë të popullatës (katër individë me madhësinë e konfiguruar).
GA-ja dhe SA-ja brenda hibridit ndajnë të njëjtin buxhet prej 200 vlerësimesh.

### Simulated Annealing (SA)

Lagjja 2D përdor tri operatorë lokalë që ruajnë vlefshmërinë:

- **Lëvizja e skajit:** zhvendos një mbetje terminale te një fqinj tjetër i
  lirë i mbetjes ngjitur me të.
- **Lëvizja e këndit:** kthen një mbetje të brendshme në këndin tjetër të
  katrorit njësi.
- **Lëvizja crankshaft:** riorganizon dy mbetje të brendshme të
  njëpasnjëshme mes pikave të ankorimit të pandryshuara të zinxhirit.

Në çdo iteracion implementimi ndërton lagjen me lëvizje të vlefshme dhe
zgjedh një fqinj në mënyrë uniforme. Përmirësimet pranohen; një lëvizje që
rrit energjinë me `delta` pranohet me probabilitetin
`exp(-delta / temperature)`. Struktura më e mirë e gjetur ruhet veçmas nga
struktura aktuale, ndaj energjia e gjendjes përfundimtare mund të jetë më e
keqe se energjia më e mirë e arritur.

```text
aktuale <- ecja fillestare e vlefshme
me_e_mira <- aktuale
për çdo iteracion derisa të mbarojë buxheti:
    T <- temperatura_fillestare * norma_ftohjes^iteracion
    fqinjet <- lëvizje unike dhe të vlefshme skaji, këndi dhe crankshaft
    nëse fqinjet janë bosh: ndalo
    kandidat <- zgjidh uniformisht një fqinj
    nëse E(kandidat) <= E(aktuale) ose random() < exp(-(E(kandidat)-E(aktuale))/T):
        aktuale <- kandidat
    nëse E(aktuale) < E(me_e_mira): me_e_mira <- aktuale
kthim: me_e_mira, aktuale
```

Përparësia e synuar është mundësia për të dalë nga minimumet lokale duke
pranuar herë pas here lëvizje më të këqija. Megjithatë, me konfigurimin e
arkivuar, `10 * 0.995^199` është afërsisht `3.68`: pas 200 iteracionesh SA
mbetet në temperaturë relativisht të lartë. Meqë temperatura minimale është
zero, skema gjeometrike nuk arrin te zero në asnjë numër të fundëm
iteracionesh.

### Genetic Algorithm (GA)

Çdo individ është varg drejtimesh. Përzgjedhja me turne zgjedh prindërit;
kryqëzimi me një pikë ndarjeje ndërthur vargjet e tyre; mutacioni zëvendëson
drejtime në mënyrë të pavarur. Pasardhësit dekodohen në koordinata. Ecjet që
vetëpriten refuzohen, nuk riparohen. Elitizmi kalon individin më të mirë në
gjeneratën pasuese dhe riprovimet e kufizuara kërkojnë pasardhës të
vlefshëm për të plotësuar popullatën.

```text
popullata <- 20 ecje vetëshmangëse të vlefshme
për çdo gjeneratë derisa të mbarojë buxheti:
    pasardhësit <- individi/individët elitë më të mirë
    derisa pasardhësit të plotësohen ose të arrihet kufiri i riprovimeve:
        prindërit <- përzgjedhje_me_turne(popullata, madhësia=3)
        fëmija <- kryqëzim_me_një_pikë(prindërit, probabiliteti=0.8)
        fëmija <- mutacion_për_çdo_hap(fëmija, probabiliteti=1/(N-1))
        dekodo fëmijën; refuzoje nëse përplaset; përndryshe vlerësoje dhe ruaje
    popullata <- pasardhësit
kthim: individi më i mirë i gjetur
```

Kërkimi me popullatë është i përshtatshëm për të ndërthurur informacion nga
konformacione të ndryshme dhe për të ruajtur disa kandidatë njëkohësisht.
Performanca varet nga paraqitja dhe operatorët: kryqëzimi mund të krijojë
shumë ecje të pavlefshme, ndërsa popullata dhe buxheti fiks kufizojnë
eksplorimin.

### Hibridi GA + SA

Hibridi përdor GA-në për eksplorim me popullatë dhe zbaton lagjen e SA-së mbi
kandidatët premtues çdo pesë gjenerata. Një rezultat i rafinimit mbahet vetëm
nëse përmirëson energjinë. Buxheti ndahet mes dy fazave, prandaj kërkimi
lokal përdor vlerësime që përndryshe do t'i mbeteshin GA-së.

```text
popullata <- 20 ecje vetëshmangëse të vlefshme
për çdo gjeneratë derisa të mbarojë buxheti i përbashkët:
    popullata <- një gjeneratë GA me elitizëm
    çdo 5 gjenerata:
        rafino individët më të mirë ceil(0.20 * madhësia_popullatës) me SA
        zëvendëso individin vetëm nëse rafinimi e përmirëson
kthim: individi më i mirë i gjetur
```

Kombinimi synon të balancojë kërkimin e gjerë me rafinimin lokal. Ai mund të
shtojë kosto pa përmirësuar zgjidhjen më të mirë, siç tregojnë matjet e
arkivuara në krahasim me GA-në.

## 4. Reduktimi i hapësirës së kërkimit dhe çfarë tregojnë matjet

Në 2D, kufiri i sipërm i ecjeve vetëshmangëse për `N >= 2` mbetje është
`4 * 3^(N-2)`: ka katër zgjedhje për hapin e parë dhe deri në tri zgjedhje
për çdo hap pasues pasi përjashtohet kthimi i menjëhershëm. Përplasjet e
tjera ulin numrin e ecjeve të vlefshme, prandaj ky është kufi i sipërm dhe
jo madhësia e saktë e hapësirës së kërkimit.

Runner-i aktual 2D përcakton pjesën e kandidatëve të eliminuar për çdo
ekzekutim si:

```text
eliminated_fraction =
    (refuzime nga përplasjet + dublikate të sakta
     + dublikate nga simetria + kandidatë të tjerë të eliminuar nga filtrimi/pruning-u)
    / kandidatë të gjeneruar
```

Kategoritë synojnë të jenë pa mbivendosje. Emëruesi është numri i
kandidatëve të gjeneruar, jo numri i të gjitha konformacioneve teorikisht të
mundshme. Metrika e eksplorimit unik është
`explored_candidates / (4 * 3^(N-2))`; për raporte shumë të vogla përdoret
forma `log10_explored_fraction`. Ky është krahasim me kufirin teorik të
sipërm, jo me madhësinë e saktë të hapësirës së kërkimit.

Këto metrika të plota nuk mund të raportohen për eksperimentet e arkivuara:
CSV-ja dhe hollësitë për ekzekutim nuk përmbajnë numëruesit e rinj të
kategorive apo numrin e gjendjeve unike të eksploruara. E vetmja vlerë e
krahasueshme që mund të merret nga skedarët e vjetër është raporti i
kandidatëve të pavlefshëm. Për të gjithë kandidatët e gjeneruar, ai është:

| Algoritmi | Kandidatë të pavlefshëm / kandidatë të gjeneruar |
|---|---:|
| GA | 54.28% |
| Hibridi GA + SA | 63.29% |
| SA | 58.45% |

Këto janë raporte propozimesh të pavlefshme, jo `eliminated_fraction` e
plotë, dhe mekanizmat e propozimit ndryshojnë sipas algoritmit. Ato nuk
duhet interpretuar si përqindje e hapësirës teorike të plotë. Mesatarisht u
gjeneruan rreth 925 kandidatë për ekzekutim në GA, 6,943 në hibrid dhe
11,542 në SA, ndërkohë që secili përdori 200 vlerësime energjie.
Propozimet e refuzuara para vlerësimit mund ta bëjnë numrin e kandidatëve
shumë më të madh se numri i vlerësimeve; ato nuk janë numër i konformacioneve
unike të eksploruara.

Konfigurimi aktual eksperimental i GA-së dhe hibridit çaktivizon reduktimin
e simetrisë për GA. Lagjja lokale e SA-së heq konformacionet dublikatë që
arriten përmes propozimeve të ndryshme lokale. Numëruesit e rinj nevojiten
për t'i ndarë këto efekte dhe për t'i krahasuar me rigorozitet; CSV-ja e
vjetër nuk e mbështet këtë krahasim.

## 5. Kompleksiteti kohor dhe hapësinor; shkallëzimi i matur

Le të jetë `N` gjatësia e sekuencës, `B` buxheti i vlerësimeve të energjisë,
`P` madhësia e popullatës GA, `K` numri i kandidatëve GA të gjeneruar duke
përfshirë riprovimet e pavlefshme, `J` numri i iteracioneve SA dhe `U` numri
i strukturave unike të ruajtura nga numëruesi i eksplorimit.

| Algoritmi | Kompleksiteti kohor bazë | Hapësira bazë e punës |
|---|---|---|
| SA 2D | `O(J * N^2)` në rastin më të keq: O(N) propozime lokale, secili potencialisht kërkon validim O(N) | `O(N^2)` për lagjen e materializuar në rastin më të keq |
| GA 2D | `O(K * N)`; zakonisht afër `O(B * N)`, por riprovimet e kufizuara mund ta rrisin numrin e tentativave mbi B | `O(P * N)` për popullatën |
| Hibridi 2D | `O(K * N + J * N^2)` për tentativat GA dhe SA lokale | `O(P * N + N^2)` |

Këto shifra përshkruajnë bërthamën e optimizuesit. Implementimi aktual
ruan gjithashtu çelësa invariantë ndaj zhvendosjes për strukturat unike të
eksploruara, duke shtuar `O(U * N)` hapësirë. Riprovimet e GA-së kanë kufi,
por çdo gjeneratë mund të bëjë deri në `max(100, 10 * B)` tentativa
pasardhësish; prandaj, me kufirin prej `B` gjeneratash të runner-it, një
kufi konservator për punën e kandidatëve të GA-së është `O(B^2 * N)`.
Hibridi ka të njëjtin kufi riprovimesh, të kombinuar me deri në `B`
iteracione SA. Këto janë kufij të implementimit, jo parashikime të kohës së
zakonshme.

### Koha dhe memoria e matur në 2D

Për të ulur ndikimin e pauzave të makinës, ky raport llogarit
`pause_suspected = runtime_seconds > 20 * cpu_seconds` dhe përjashton
ekzekutimet e shënuara nga kuantilet dhe përshtatja e shkallëzimit kohor.
Nëntëmbëdhjetë rreshta e plotësojnë kushtin: 17 ekzekutime GA me kohë CPU të
regjistruar si zero dhe kohë muri nën 20 ms, një ekzekutim i gjatë SA dhe një
ekzekutim i gjatë hibrid. Rreshtat me zero CPU mund të pasqyrojnë rezolucionin
e kohëmatësit dhe jo pauza; kushti i shënon mekanikisht. Dy rreshtat më të
spikatur janë 115.93 s kohë muri / 1.58 s CPU për SA dhe 7,087.74 s kohë
muri / 1.23 s CPU për hibridin. CSV-ja e arkivuar nuk ka kolonë të ruajtur
`pause_suspected`, ndaj shënimi llogaritet vetëm për këtë raport. Vetëm nga
raporti kohor nuk nxirret shkaku i pauzës.

| Algoritmi | Ekzekutime të përdorura për kohën | Mediana e kohës së murit (s) | IQR i kohës së murit (s) | Mesatarja e memories së gjurmuar (KiB) |
|---|---:|---:|---:|---:|
| GA | 383 / 400 | 0.02645 | 0.01744 | 21.38 |
| Hibridi GA + SA | 399 / 400 | 0.31497 | 0.29245 | 25.95 |
| SA | 399 / 400 | 0.56868 | 0.50709 | 24.88 |

Memoria është kulmi i alokimeve Python i matur nga `tracemalloc`, jo RSS-i i
procesit apo memoria totale e sistemit. Kolona e memories përdor të gjitha
ekzekutimet; vetëm përmbledhjet e kohës përjashtojnë rreshtat e shënuar.

Për një përshtatje përshkruese të shkallëzimit, llogaritëm medianën e kohës
së murit për secilën gjatësi pasi përjashtuam rreshtat e shënuar, pastaj
përshtatëm me katrorë minimalë `log(median(runtime))` kundrejt `log(N)`.
Rezultatet janë këta eksponentë empirikë të ligjit të fuqisë:

| Algoritmi | Eksponenti beta i përshtatur | R-katror |
|---|---:|---:|
| GA | 0.778 | 0.941 |
| Hibridi GA + SA | 1.484 | 0.997 |
| SA | 1.567 | 0.996 |

U matën vetëm pesë gjatësi nga 8 deri në 30 dhe një buxhet i vetëm fiks.
Përshtatjet përshkruajnë këtë interval të vogël; ato nuk vërtetojnë
kompleksitetin asimptotik. Shkallëzimi pothuaj linear i medianës së matur
është në përputhje me kufijtë teorikë, sepse `N` është i vogël, buxheti i
vlerësimeve është fiks dhe puna më e keqe e lagjes lokale nuk ndodh
domosdoshmërisht në çdo lëvizje.

## 6. Konfigurimi eksperimental, cilësia, konvergjenca dhe grafikët

Matrica kryesore ka katër modele sintetike HP dhe katër prefikse proteinash
nga UniProt për secilën nga gjatësitë 8, 12, 16, 20 dhe 30. Secili prej 40
rasteve u ekzekutua dhjetë herë me seed-e të derivuara dhe të riprodhueshme
për SA, GA dhe hibridin. Të 1,200 rreshtat u përfunduan. Çdo ekzekutim
përdori saktësisht 200 vlerësime energjie. Tabela paraqet mesataret e
energjisë më të mirë të gjetur në ekzekutime; vlera më e ulët (më negative)
është më e mirë.

| Gjatësia | Mesatarja e energjisë më të mirë GA | Mesatarja e energjisë më të mirë hibrid | Mesatarja e energjisë më të mirë SA |
|---:|---:|---:|---:|
| 8 | -1.63 | -1.61 | -1.56 |
| 12 | -2.90 | -2.66 | -2.31 |
| 16 | -4.16 | -4.11 | -3.14 |
| 20 | -5.01 | -4.86 | -3.34 |
| 30 | -7.35 | -7.08 | -5.01 |

Në të gjitha gjatësitë së bashku, mesataret e energjisë më të mirë ishin
`-4.210` për GA, `-4.065` për hibridin dhe `-3.073` për SA. Mesatarja e
energjisë së gjendjes përfundimtare të SA-së ishte `-1.090`, çka tregon pse
energjia më e mirë e ruajtur gjatë kërkimit është masë më e dobishme:
gjendja përfundimtare mund të jetë më e keqe pas pranimit të lëvizjeve në
ngjitje.

### Krahasimi i çiftuar për sekuenca identike

Për krahasim të drejtë u përdor skripti
`scripts/analyze_matched_sequences.py`. Ai mban vetëm ekzekutimet kur GA,
hibridi dhe SA kanë të njëjtën sekuencë, rast prove, numër përsëritjeje,
seed bazë dhe buxhet; çdo ekzekutim ka 200 vlerësime energjie. Të dhënat
arkivuara përmbajnë 40 raste/sekuenca, secila me 10 përsëritje për algoritëm,
pra 400 grupe të plota treshe (1,200 ekzekutime). Nuk u hoq asnjë rast nga
arkivi, sepse të gjitha plotësojnë kushtin e përputhjes. Nëse të dhënat
ndryshojnë, skripti përjashton grupet pa të tre algoritmat.

| Gjatësia | GA: energjia mesatare më e mirë | Hibridi | SA |
|---:|---:|---:|---:|
| 8 | -1.625 | -1.612 | -1.562 |
| 12 | -2.900 | -2.662 | -2.312 |
| 16 | -4.162 | -4.112 | -3.138 |
| 20 | -5.012 | -4.862 | -3.338 |
| 30 | -7.350 | -7.075 | -5.012 |

Në këto sekuenca, GA ka energjinë mesatare më të ulët për secilën gjatësi.
Në krahasimin çift më çift të 400 ekzekutimeve përkatëse, GA ishte më i mirë
se hibridi në 79 raste, barazoi në 270 dhe ishte më i dobët në 51. Kundrejt
SA-së, GA ishte më i mirë në 191, barazoi në 199 dhe ishte më i dobët në 10.
Kjo përshkruan vetëm këtë grup eksperimentesh; nuk garanton të njëjtën renditje
për sekuenca ose seed-e të tjera.

Skedarët e riprodhueshëm janë te `results/analysis/matched_sequences/`:
`matched_runs.csv`, `same_sequence_summary.csv`, `paired_win_counts.csv` dhe
dy grafikët më poshtë.

![Energjia sipas gjatësisë për sekuenca dhe përsëritje të përputhura](results/analysis/matched_sequences/plots/matched_energy_by_length.png)

![Energjia mesatare e secilës sekuencë identike për secilin algoritëm](results/analysis/matched_sequences/plots/matched_energy_by_sequence.png)

### Optimumi i saktë për sekuencat e shkurtra

Për tetë sekuencat HP të dallueshme me gjatësi 8, u enumeruan të gjitha
2,172 ecjet vetëshmangëse në rrjetën katrore. Energjia minimale mes këtyre
ecjeve është optimum i saktë për secilën sekuencë të testuar. Çdo algoritëm
ka 80 ekzekutime përkatëse (tetë raste herë dhjetë seed-e):

| Algoritmi | Ekzekutime që arritën optimumin e saktë | Hendeku mesatar i energjisë ndaj optimumit |
|---|---:|---:|
| GA | 80 / 80 (100.00%) | 0.000 |
| Hibridi GA + SA | 79 / 80 (98.75%) | 0.013 |
| SA | 75 / 80 (93.75%) | 0.063 |

Këto rezultate mbështesin performancën e GA-së vetëm në këtë nënbashkësi të
vogël të enumeruar; ato nuk nënkuptojnë se GA do të gjejë optimum global për
gjatësi më të mëdha.

### Konvergjenca

CSV-ja e konvergjencës përmbledh energjinë më të mirë deri në atë pikë për
400 ekzekutimet e secilit algoritëm. Medianat në pikat e zgjedhura janë:

| Vlerësime | GA | Hibridi GA + SA | SA |
|---:|---:|---:|---:|
| 20 | -3 | -3 | -2 |
| 50 | -3 | -3 | -2 |
| 100 | -4 | -3* | -3 |
| 200 | -4 | -3 | -3 |

`*` Pika më e fundit e regjistruar për hibridin, në ose para 100
vlerësimeve, është 95. Me buxhetin e plotë prej 200 vlerësimesh, mediana e
energjisë më të mirë të GA-së është më e ulët se ajo e hibridit dhe SA-së.
Mediana e numrit të vlerësimeve kur secili ekzekutim arriti rezultatin e vet
më të mirë ishte 20 për GA, 20 për hibridin dhe 21 për SA.

### Grafikët ekzistues nga rezultatet

Grafikët më poshtë janë PNG-të ekzistuese te `results/analysis/plots/` dhe
janë përfshirë drejtpërdrejt nga ajo direktori. Titujt dhe etiketat brenda
figurave janë ato të skedarëve origjinalë. Grafiku historik i kohës dhe CSV-të
përmbledhëse janë krijuar përpara shënimit të pauzave; për krahasimin e kohës
së kaluar përdorni tabelën robuste me medianë dhe IQR më sipër.

![Energjia përfundimtare sipas gjatësisë së proteinës](results/analysis/plots/final_energy_vs_length.png)

![Koha sipas gjatësisë së proteinës](results/analysis/plots/runtime_vs_length.png)

![Memoria sipas gjatësisë së proteinës](results/analysis/plots/memory_vs_length.png)

![Kurbat e konvergjencës](results/analysis/plots/convergence_curves.png)

![Kandidatët e vlefshëm dhe të pavlefshëm](results/analysis/plots/valid_vs_invalid_candidates.png)

![Krahasimi i algoritmeve sipas rastit](results/analysis/plots/algorithm_comparison_by_case.png)

Nuk ka grafik të energjisë përfundimtare kundrejt buxhetit, sepse CSV-ja
kryesore e arkivuar ka vetëm një vlerë buxheti (200) dhe direktoria e
rezultateve nuk përmban CSV të studimit të buxheteve. Nga këto të dhëna nuk
mund të nxirret kurbë mes buxheteve.

### Eksperiment shtesë me sekuenca më të gjata

Për të parë si sillen algoritmet në zinxhirë më të gjatë, u ekzekutuan sërish
SA, GA dhe hibridi GA + SA në të njëjtat katër raste: dy gjatësi të sekuencës
sintetike `syn_H70` (40 dhe 50 mbetje) dhe dy prefikse të proteinës reale HBB
(40 dhe 50 mbetje). Çdo rast u përsërit tri herë për secilin algoritëm. Të
36 ekzekutimet përfunduan me strukturë të vlefshme dhe secili përdori saktësisht
500 vlerësime energjie. Seed-et bazë u përputhën për krahasimet çift më çift.
Energjia më e ulët, pra më negative, tregon rezultat më të mirë sipas modelit HP.

| Gjatësia | Algoritmi | Energjia mesatare më e mirë | Koha mediane (sekonda) |
|---:|---|---:|---:|
| 40 | GA | -14.00 | 0.31 |
| 40 | Hibridi GA + SA | -13.33 | 20.29 |
| 40 | SA | -10.33 | 21.76 |
| 50 | GA | -16.17 | 0.24 |
| 50 | Hibridi GA + SA | -16.00 | 24.64 |
| 50 | SA | -13.17 | 30.80 |

Në 12 krahasimet e përputhura, GA doli më mirë se SA në 9 raste (2 barazime);
GA dhe hibridi patën rezultate të afërta: GA fitoi 5 herë, hibridi 4 herë dhe
3 përfunduan barazim. GA dha mesataren më të ulët të energjisë në të dyja
gjatësitë dhe kohën më të shkurtër në këtë provë. Hibridi ishte afër GA-së në
energjinë mesatare për gjatësi 50. Rezultatet sugjerojnë se GA është zgjedhja
më e mirë nga këto tri metoda për këtë grup të vogël sekuencash, kur merren
parasysh bashkë cilësia dhe koha. Tri përsëritje për rast nuk mjaftojnë për të
përgjithësuar renditjen te sekuenca të tjera.

Koha për SA-në dhe hibridin ishte dukshëm më e lartë se për GA-në. Kjo është
matje e implementimeve aktuale me instrumentimin e eksperimentit; ajo nuk
izolon vetëm koston teorike të algoritmeve dhe varet nga implementimi.

Grafikët për këtë provë të veçantë:

![Energjia mesatare sipas gjatësisë për tri algoritmet](results/large_sequence_comparison/plots/energy_by_length.png)

![Energjia për secilën sekuencë të njëjtë](results/large_sequence_comparison/plots/energy_by_sequence.png)

![Koha mediane sipas gjatësisë](results/large_sequence_comparison/plots/runtime_by_length.png)

Të dhënat e riprodhueshme janë te `results/large_sequence_comparison/`:
`runs.csv`, `summary_by_sequence.csv`, `paired_energy.csv` dhe
`paired_comparison.csv`. Skripti është `scripts/benchmark_large_sequences.py`.
Ky është eksperiment shtesë me buxhet 500; rezultatet kryesore historike më
sipër mbeten të bazuara në buxhetin e tyre prej 200 vlerësimesh.

## 7. Diskutim kritik dhe kufizimet

Me buxhetin e arkivuar prej 200 vlerësimesh, hibridi **nuk e tejkalon GA-në**
në përgjithësi. GA ka mesataren më të mirë të energjisë më të mirë (`-4.210`
kundrejt `-4.065`), medianën më të ulët të kohës së murit (rreth 0.026 s
kundrejt 0.315 s) dhe mesataren më të ulët të kulmit të memories së gjurmuar
(21.38 KiB kundrejt 25.95 KiB). Hibridi është rreth 12 herë më i ngadalshëm
se GA sipas medianës së kohës. Ai ia kalon SA-së në mesataren e energjisë më
të mirë (`-4.065` kundrejt `-3.073`) dhe në medianën e kohës (0.315 s
kundrejt 0.569 s), por përdor pak më shumë memorie të matur. Në nënbashkësinë
e saktë me gjatësi 8, GA ka gjithashtu përqindjen më të lartë të arritjes së
optimumit. Tabela e konvergjencës tregon se hibridi barazohet me GA-në në
fillim, por nuk arrin energjinë mediane më të ulët të GA-së në fund të
buxhetit fiks.

Krahasimi i gjendjeve të eksploruara nuk është i mundur: rezultatet e
arkivuara nuk regjistrojnë strukturat unike të eksploruara apo numëruesit e
rinj të kategorive të eliminimit. Totali i kandidatëve të gjeneruar dhe
raporti i kandidatëve të pavlefshëm nuk mund të zëvendësojnë numrin e
gjendjeve unike. Po kështu, grupi i të dhënave me vetëm një buxhet nuk mund
të tregojë nëse buxhetet më të mëdha përmirësojnë ftohjen e SA-së ose si
ndryshon cilësia me buxhetin. Skema e SA-së dhe kufiri prej 200
iteracionesh e bëjnë këtë veçanërisht të rëndësishme: pas iteracionit 199,
SA mbetet në temperaturë rreth 3.68.

Kufizime të tjera janë modeli binar i thjeshtuar HP, diskretizimi në rrjetë,
varësia stokastike nga seed-et dhe numri i kufizuar i sekuencave e
përsëritjeve në provën shtesë. Rezultatet janë dëshmi për këto implementime,
rastet dhe buxhetet e testuara; ato nuk provojnë se hibridi është përgjithësisht
më i dobët ose se ndonjë algoritëm parashikon strukturën reale të proteinave.
Kufijtë teorikë të ecjeve numërojnë ecje të mundshme, jo konformacione me energji
të ndryshme; edhe kur është e disponueshme, pjesa e kandidatëve të eliminuar
llogaritet kundrejt propozimeve të gjeneruara, jo kundrejt hapësirës së saktë
të kërkimit.

## Referenca për riprodhueshmëri

- Të dhënat për çdo ekzekutim: `results/experiment_runs.csv`
- Përmbledhja sipas rastit: `results/experiment_summary.csv`
- Tabelat dhe grafikët e analizës: `results/analysis/`
- Objektivi dhe validimi 2D: `src/hp_folding/energy.py`,
  `src/hp_folding/structure.py`
- Optimizuesit dhe lëvizjet 2D: `src/hp_folding/simulated_annealing.py`,
  `src/hp_folding/genetic_algorithm.py`, `src/hp_folding/hybrid_optimizer.py`,
  `src/hp_folding/local_moves.py`
- Kufijtë e ecjeve dhe çelësat e eksplorimit: `src/hp_folding/search_space.py`
- Konfigurimi dhe matjet eksperimentale: `src/hp_folding/experiment_runner.py`
