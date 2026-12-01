# Palosja dhe optimizimi i proteinave me modelin HP

## Qëllimi i projektit

Projekti demonstron se si mund të kërkohet një palosje me energji të ulët
duke përdorur tre metoda optimizimi: Simulated Annealing (SA), Genetic
Algorithm (GA) dhe një algoritëm hibrid GA + SA. Programi pranon një sekuencë
aminoacidesh, e kthen në modelin H/P, krijon forma kandidate në rrjetë
katrore 2D dhe krahason rezultatet e algoritmeve.

Ky është projekt algoritmik me model të thjeshtuar 2D, jo parashikues i
strukturës reale 3D apo i formës biologjike të një proteine.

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
aq më e ulët energjia dhe aq më i mirë rezultati sipas këtij modeli.

## Algoritmet

### Simulated Annealing (SA)

SA nis nga një strukturë e vlefshme dhe provon ndryshime lokale, si lëvizje
skaji, qosheje ose crankshaft. Pranon gjithmonë një ndryshim që e ul energjinë;
ndonjëherë pranon edhe një ndryshim më të keq, me probabilitet që zvogëlohet
ndërsa temperatura ftohet. Kjo e ndihmon të dalë nga minimumet lokale.
Programi ruan strukturën më të mirë të gjetur, edhe nëse gjendja e fundit
është më e keqe.

### Genetic Algorithm (GA)

GA punon me një popullatë strukturash kandidate. Zgjedh strukturat me energji
më të mirë si prindër, i bashkon përmes crossover-it dhe ndryshon disa hapa
me mutacion. Kandidatët e pavlefshëm, për shembull ata që mbivendosen,
refuzohen. Elitizmi ruan disa nga zgjidhjet më të mira në gjeneratën pasuese.

### Algoritmi hibrid (GA + SA)

Hibridi përdor GA-në për të eksploruar shumë struktura dhe SA-në për të
përmirësuar lokalisht disa kandidatë premtues. Kështu kombinon kërkimin e
popullatës me rregullimin hap pas hapi. GA dhe SA brenda hibridit ndajnë
buxhetin e evaluimeve të atij ekzekutimi.

Asnjë algoritëm nuk garanton gjetjen e optimumit global. Rezultatet varen nga
sekuenca, seed-i dhe buxheti i evaluimeve.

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
- zgjedhësh SA, GA, Hybrid ose të gjithë algoritmet;
- caktosh maksimumin e evaluimeve dhe seed-in;
- shohësh strukturat 2D me aminoacide dhe me H/P;
- krahasosh energjinë, evaluimet, kohën dhe memorien në tabelën përmbledhëse.

Për tabelën krahasuese zgjidh **Të gjithë (SA, GA, Hybrid)**. Serveri ndalet
me `Ctrl+C`. XAMPP nuk nevojitet për këtë faqe lokale.

## Eksperimentet dhe testet

Runner-i opsional ekzekuton testet e përsëritura për SA, GA dhe Hybrid, dhe
ruan rezultatet në folderin `results`:

```powershell
$env:PYTHONPATH = "src"
python -m hp_folding.experiment_runner
```

Analiza e CSV-ve të gjeneruara:

```powershell
python -m hp_folding.experiment_analysis results\experiment_runs.csv --output-dir results\analysis
```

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
- `src\hp_folding\cli.py` — programi për terminal.
- `src\hp_folding\webapp.py` dhe `web.html` — serveri dhe ndërfaqja web.
- `src\hp_folding\experiment_runner.py` — ekzekutimi i eksperimenteve.
- `tests\` — testet automatike.
