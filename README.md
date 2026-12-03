# Palosja dhe optimizimi i proteinave me modelin HP

## Qëllimi i projektit

Projekti demonstron kërkimin e një palosjeje me energji të ulët përmes
Simulated Annealing (SA), Genetic Algorithm (GA) dhe algoritmit hibrid GA +
SA. Sekuenca e aminoacideve kthehet në modelin H/P dhe mund të paloset në
rrjetë katrore 2D ose kubike 3D. Faqja web ekzekuton dhe krahason të dy
dimensionet. CLI-ja ofron buxhet, kufi kohe, energji H-H dhe kufizime
strukturore; studimet eksperimentale dhe grafikët e shkallëzimit aktualisht
mbulojnë modelin 2D.

Ky është projekt algoritmik me modele të thjeshtuara në rrjetë, jo
parashikues i strukturës biologjike reale të një proteine.

## Si funksionon modeli HP

Secili aminoacid klasifikohet si hidrofobik (`H`) ose polar (`P`):

- **Hidrofobik:** A, C, G, I, L, M, F, P, W, Y, V
- **Polar:** R, N, D, Q, E, K, S, T, H

Shkronja `P` mund të nënkuptojë prolinën në sekuencën e aminoacideve, por
mbetjen polare në sekuencën HP. Për shembull, `ACDE` kthehet në `HHPP`.
Programi shfaq sekuencën origjinale, vargun H/P dhe përputhjen pozicion pas
pozicioni.

Në strukturën 2D, çdo aminoacid zë një pikë në rrjetë. Aminoacidet e
njëpasnjëshme lidhen me hapa lart, poshtë, majtas ose djathtas. Struktura
kandidate duhet:

1. Të jetë e lidhur: aminoacidet pasuese janë pika fqinje në rrjetë.
2. Të mos mbivendoset: dy aminoacide nuk mund të zënë të njëjtën pikë.

Modeli jep energji negative për kontaktet mes aminoacideve `H` që janë
fqinje në rrjetë, por jo pasuese në sekuencë. Sa më shumë kontakte të tilla,
aq më e ulët energjia dhe aq më i mirë rezultati sipas këtij modeli:

```text
E(S) = -epsilon * C_HH(S)
```

`C_HH` është numri i çifteve H-H jo të njëpasnjëshme që janë fqinje në
rrjetë; `epsilon` është pesha pozitive e kontaktit (në CLI jepet si vlerë
negative me `--hh-energy`). Përplasjet nuk marrin energji: strukturat e
mbivendosura refuzohen si të pavlefshme. Kjo e bën kufizimin e vetë-shmangies
kusht të fortë, jo zgjidhje të pranueshme me penalitet.

## Algoritmet

### Simulated Annealing (SA)

SA nis nga një strukturë e vlefshme dhe provon ndryshime lokale, si lëvizje
skaji, qosheje ose crankshaft. Pranon gjithmonë një ndryshim që e ul energjinë;
ndonjëherë pranon edhe një ndryshim më të keq, me probabilitet që zvogëlohet
ndërsa temperatura ftohet. Kjo e ndihmon të dalë nga minimumet lokale.
Programi ruan strukturën më të mirë të gjetur, edhe nëse gjendja e fundit
është më e keqe. Në mënyrën 3D, lëvizja lokale rrotullon një pjesë të zinxhirit
rreth një boshti të rrjetës kubike.

### Genetic Algorithm (GA)

GA punon me një popullatë strukturash kandidate. Zgjedh strukturat me energji
më të mirë si prindër, i bashkon përmes crossover-it dhe ndryshon disa hapa
me mutacion. Kandidatët e pavlefshëm, për shembull ata që mbivendosen,
refuzohen. Elitizmi ruan disa nga zgjidhjet më të mira në gjeneratën pasuese.
Në 3D, gjenomi përbëhet nga hapa në gjashtë drejtimet e mundshme të kubit.

### Algoritmi hibrid (GA + SA)

Hibridi përdor GA-në për të eksploruar shumë struktura dhe SA-në për të
përmirësuar lokalisht disa kandidatë premtues. Kështu kombinon kërkimin e
popullatës me rregullimin hap pas hapi. GA dhe SA brenda hibridit ndajnë
buxhetin e evaluimeve të atij ekzekutimi. Në mënyrën 3D, së pari përdoret
një pjesë e buxhetit për GA dhe pjesa e mbetur për rafinim me SA.

Asnjë algoritëm nuk garanton gjetjen e optimumit global. Rezultatet varen nga
sekuenca, seed-i dhe buxheti i evaluimeve.

## Hapësira e kërkimit dhe kompleksiteti

Për një zinxhir me `N` mbetje, numri i konfigurimeve të mundshme rritet
eksponencialisht. Kufiri i sipërm i ecjeve vetë-shmangëse është
`4 * 3^(N-2)` në 2D dhe `6 * 5^(N-2)` në 3D për `N >= 2` (hapi i parë ka
respektivisht 4 ose 6 zgjedhje; kthimi i menjëhershëm ndalohet). Prandaj
programi nuk i enumeron të gjitha strukturat.

Reduktimi i hapësirës bëhet në disa nivele:

- Zinxhiri krijohet si ecje vetë-shmangëse; pozicionet e zëna kontrollohen
  gjatë ndërtimit dhe përplasja refuzohet para evaluimit të energjisë.
- SA shqyrton fqinjë të arritshëm me lëvizje lokale, jo të gjitha strukturat.
  Propozimet e pavlefshme refuzohen dhe gjendjet e përsëritura mund të
  shmangen.
- GA ka popullatë të kufizuar, elitizëm dhe buxhet të përbashkët vlerësimesh;
  kandidatë të pavlefshëm, dublikatë dhe simetri mund të eliminohen.
- Buxheti `--max-evaluations` kufizon numrin e vlerësimeve të energjisë.
  Kufiri opsional `--time-limit` ndalon ekzekutimin sipas kohës.

Kompleksitetet e mëposhtme janë për një strukturë me `N` mbetje dhe `B`
evaluime të vlefshme; një evaluim energjie/validimi kushton `O(N)`:

| Algoritmi | Koha | Memoria shtesë | Arsyeja |
|---|---:|---:|---|
| SA | `O(BN)` | `O(N)` | Mban gjendjen aktuale dhe më të mirën; çdo lëvizje lokale dhe energji kontrollon zinxhirin. |
| GA | `O(BN)` zakonisht | `O(PN)` | `P` është madhësia e popullatës; dekodimi dhe vlerësimi i kandidatëve janë linearë. Refuzimet e shumta mund ta rrisin kohën, por tentativat e pasardhësve kufizohen. |
| Hybrid GA+SA | `O(BN)` zakonisht | `O(PN)` | Buxheti ndahet mes GA-së dhe rafinimit SA; ruan popullatën dhe kandidatin më të mirë. |

Këto janë kufij praktikë për implementimin, jo garanci për optimumin global.
Në eksperimentet 2D maten veçmas evaluimet, propozimet e vlefshme/të
pavlefshme, koha, memoria e gjurmuar, energjia dhe përparimi gjatë kërkimit.
Web-i shfaq përqindjen e kandidatëve të pavlefshëm; kjo është masë empirike
e refuzimit të propozimeve, jo përqindje e saktë e të gjitha konfigurimeve
teorike të eliminuara.

## Nisja në Windows PowerShell

Hap PowerShell në folderin e projektit:

```powershell
cd "C:\Users\PC\Desktop\Xampp\htdocs\AI-Based-Protein-Structure"
```

Vendos rrugën e paketës:

```powershell
$env:PYTHONPATH = "src"
```

Nevojitet Python 3.10 ose më i ri. Për funksionet bazë të palosjes dhe faqen
web mjafton Python. Për analizën, grafikat PNG dhe analizën e eksperimenteve
instalo varësitë:

```powershell
python -m pip install -r requirements.txt
```

### Përdorimi nga terminali me pyetje interaktive

Nise CLI-në pa argumente; programi pyet për gjatësinë, algoritmin, numrin
maksimal të evaluimeve dhe seed-in:

```powershell
python -m hp_folding.cli
```

Sekuenca gjenerohet rastësisht nga gjatësia që jep. Për shembull, gjatësia
`8` krijon sekuencë me 8 aminoacide.

### Përdorimi nga terminali me sekuencë të caktuar

```powershell
python -m hp_folding.cli --sequence ACDEFGHIKL --algorithm all --max-evaluations 200 --seed 42
```

`--algorithm` pranon `sa`, `ga`, `hybrid` ose `all`. Për gjenerim rastësor
nga terminali mund të përdorësh edhe:

```powershell
python -m hp_folding.cli --length 8 --algorithm hybrid --max-evaluations 100 --seed 42
```

Për kufi kohe dhe ruajtje të vizatimit si PNG:

```powershell
python -m hp_folding.cli --sequence ACDE --algorithm hybrid --max-evaluations 200 --time-limit 30 --seed 42 --png results\fold.png
```

Për parametrin e energjisë H-H dhe kufizime strukturore 2D:

```powershell
python -m hp_folding.cli --sequence ACDEFG --algorithm all --hh-energy -2 --constraints constraints.json
```

`constraints.json` përdor indekse zero-based; çelësat janë `fixed_contacts`
(çifte mbetjesh jo të njëpasnjëshme), `forbidden_positions` (koordinata 2D)
dhe `fixed_directions` (hapa `R`, `L`, `U` ose `D`). Për shembull:

```json
{
  "fixed_contacts": [[0, 4]],
  "forbidden_positions": [[2, 1]],
  "fixed_directions": {"0": "R"}
}
```

Kur përdoret `all`, terminali shfaq strukturat me aminoacide dhe me H/P për
secilin algoritëm, si dhe tabelën krahasuese.

## Faqja web lokale

Nga folderi i projektit në PowerShell, nise serverin:

```powershell
$env:PYTHONPATH = "src"
python -m hp_folding.webapp
```

Mbaje terminalin hapur dhe vizito [http://127.0.0.1:8000](http://127.0.0.1:8000).
Faqja lejon të:

- shkruash një sekuencë aminoacidesh ose zgjedhësh gjatësinë për sekuencë
  rastësore;
- zgjedhësh modelin 2D katror ose modelin real 3D në rrjetë kubike;
- zgjedhësh SA, GA, Hybrid ose të gjithë algoritmet;
- caktosh maksimumin e evaluimeve dhe seed-in;
- shohësh strukturat me aminoacide dhe me H/P; pamja 3D rrotullohet me
  tërheqje të mausit dhe zmadhohet me rrotën;
- krahasosh energjinë, kandidatët e vlefshëm/të pavlefshëm, evaluimet,
  kohën dhe memorien në tabelën përmbledhëse.

Për tabelën krahasuese zgjidh **Të gjithë (SA, GA, Hybrid)**. Serveri ndalet
me `Ctrl+C`. XAMPP nuk nevojitet për këtë faqe lokale. Edhe në 3D shfaqen
numërimet e kandidatëve dhe memoria e gjurmuar.

## Eksperimentet dhe testet

Runner-i ekzekuton raste sintetike dhe prefikse proteinash reale në gjatësi
8, 12, 16, 20 dhe 30, me 10 seed-e për secilin algoritëm (1,200 ekzekutime
me konfigurimin standard). CSV-të përmbajnë të dhënat për çdo ekzekutim dhe
përmbledhjet. Pastaj analiza prodhon grafikë për energjinë, kohën, memorien,
konvergjencën, kandidatët e vlefshëm/pavlefshëm dhe krahasimin sipas rastit:

```powershell
$env:PYTHONPATH = "src"
python -m hp_folding.experiment_runner
python -m hp_folding.experiment_analysis results\experiment_runs.csv --output-dir results\analysis
python scripts/analyze_matched_sequences.py
```

Skripti i sekuencave të përputhura mban vetëm grupet e plota SA, GA dhe hibrid
me sekuencë, rast, përsëritje, seed bazë dhe buxhet identik. Ai krijon të
dhënat e filtruara, përmbledhjen për secilën sekuencë, numërimin e fitoreve
çift më çift dhe dy grafikë te `results\analysis\matched_sequences\`.
Në arkiv, të 40 rastet përputhen mes tri algoritmeve (400 treshe ekzekutimesh).

Grafikët gjenden te `results\analysis\plots\`; tabelat CSV te
`results\analysis\`. Përdorimi i disa gjatësive dhe seed-eve ndihmon të
krahasohet cilësia dhe kostoja praktike. Për studim të ndikimit të buxhetit
përdor:

```powershell
python -m hp_folding.experiment_runner --budget-study
```

Ekzekutimi i plotë i studimit të buxhetit është i madh; për kontroll të shpejtë
ekzekuto `python -m hp_folding.experiment_runner --budget-study --smoke-test`.
Rezultatet 3D nuk përfshihen ende në runner-in e eksperimenteve dhe grafikët
e shkallëzimit; 3D mund të provohet dhe krahasohet në faqen web. Tabela web
tregon energjinë, numrin e kandidatëve të gjeneruar/të vlefshëm/të
pavlefshëm, evaluimet, kohën dhe memorien e gjurmuar.

CSV-të e eksperimenteve përfshijnë numrin e kandidatëve të refuzuar si
përplasje, dublikatat e sakta, dublikatat ekuivalente nga simetria dhe
kandidatët e tjerë të hequr nga filtrimi/pruning. Këto janë kategori pa
mbivendosje: dublikatat e simetrisë nuk përfshihen te dublikatat e sakta,
përplasjet nuk përsëriten te pruning dhe pruning numëron refuzime të tjera
kandidate (p.sh. filtrat e kufizimeve ose buxhetit). `eliminated_fraction`
është shuma e tyre pjesëtuar me **kandidatët e gjeneruar** në atë ekzekutim;
nuk është përqindje e hapësirës së plotë të kërkimit.
`explored_candidates` numëron strukturat unike që morën vlerësim energjie.
Krahasohet me kufirin teorik të ecjeve vetëshmangëse në rrjetë katrore,
`4 * 3^(N-2)` për gjatësi `N >= 2` (dhe 1 për `N = 1`). Raportohet
`explored_fraction` dhe forma `log10_explored_fraction` për vlera shumë të
vogla. Ky është vetëm një kufi i sipërm teorik, jo madhësia e saktë e
hapësirës së kërkimit për modelin apo algoritmin. Hapat e koordinatave të
shmangur pas zbulimit të përplasjes maten veçmas dhe nuk numërohen dy herë si
kandidatë të eliminuar. Grafiku `search_space_metrics_vs_length.png` paraqet
të dy raportet sipas gjatësisë dhe algoritmit.

Për të ekzekutuar testet:

```powershell
$env:PYTHONPATH = "src"
python -m unittest discover -s tests -v
```

## Struktura kryesore e projektit

- `src\hp_folding\sequence_processing.py` — validimi i aminoacideve dhe
  përkthimi në H/P.
- `src\hp_folding\structure.py` — përfaqësimi dhe validimi i strukturës 2D.
- `src\hp_folding\energy.py` — llogaritja e energjisë dhe kontakteve H-H.
- `src\hp_folding\simulated_annealing.py` — algoritmi SA.
- `src\hp_folding\genetic_algorithm.py` — algoritmi GA.
- `src\hp_folding\hybrid_optimizer.py` — algoritmi hibrid.
- `src\hp_folding\optimizer_3d.py` — strukturat, energjia dhe algoritmet 3D.
- `src\hp_folding\cli.py` — programi për terminal.
- `src\hp_folding\webapp.py` dhe `web.html` — serveri dhe ndërfaqja web.
- `src\hp_folding\experiment_runner.py` — ekzekutimi i eksperimenteve.
- `tests\` — testet automatike.
