# 08 – Induktivität einer Spule

## HTML-Version

[Simulation im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/08_induktivitaet/simulation.html)

HTML-Version mit Messreihen, Modellkurve und Linearisierung. JavaScript-Modelltests bestanden; interaktiver Browsertest auf Zielgeräten offen.

## Python-Version

```bash
python -m pip install numpy matplotlib
python induktivitaet.py
```

Python mit Tkinter ist erforderlich.

## Bedienung und Untersuchungen

- Windungszahl n, Querschnitt A, Spulenlänge l und relative Permeabilität μ_r jeweils mit Regler oder direkter Zahleneingabe verändern. Bei μ_r = 1 liegt eine Luftspule vor, bei höheren Werten ein idealer linearer Kern.
- Untersuchung auswählen: L(n), L(A), L(l), L(μ_r) oder U_ind(dI/dt). Jeweils nur die gewählte Größe variieren, Messpunkte aufnehmen und in Tabelle und Diagramm vergleichen.
- Die Modellkurve ist zunächst verborgen und kann zur Kontrolle eingeblendet werden. Zusätzlich lassen sich die Modellformeln ausblenden.
- Zur Linearisierung bei Windungszahl die Darstellung L(n²) und bei Spulenlänge L(1/l) auswählen; die gespeicherten Messpunkte bleiben erhalten.
- Die momentane Stromstärke I verändert B und den magnetischen Fluss, aber nicht L. Die Stromänderungsrate dI/dt bestimmt U_ind = −L dI/dt. Die beiden Größen sind als unabhängige Momentanwerte einstellbar.
- Neue Untersuchungsgröße oder Änderung eines konstant zu haltenden Spulenparameters löscht die Messreihe, um unterschiedliche Versuchsbedingungen nicht zu vermischen.

## Modell

Ideale lange Spule: L = μ_0 μ_r n² A/l, B = μ_0 μ_r n I/l, Φ = B A und Ψ = n Φ = L I. Das Feld ist homogen, der Kern füllt den Querschnitt vollständig und hat konstante Permeabilität. Die Spulenskizze ist schematisch und stellt weder die tatsächliche Windungszahl noch die Abmessungen maßstabsgetreu dar. Keine Streufelder, Endeffekte, Sättigung oder Hysterese; insbesondere größere Werte von μ_r sind Modellparameter, keine realen materialtypischen Magnetisierungskennlinien. Bei kurzen Spulen bzw. großen Flussdichten werden Modellhinweise angezeigt.

## Prüfung

```bash
python induktivitaet.py --test
```

Sechs automatische Modell- und Darstellungstests bestanden; Python-Version freigegeben.
