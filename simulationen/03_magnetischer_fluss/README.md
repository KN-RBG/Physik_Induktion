# 03 – Magnetischer Fluss und allgemeines Induktionsgesetz

Python- und HTML-Simulation zu Abschnitt 3.3 des Unterrichtsskripts (Kursstufe JG1/JG2).

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Induktion/simulationen/03_magnetischer_fluss/simulation.html).

## Start

```bash
python -m pip install numpy matplotlib
python magnetischer_fluss.py
```

Python 3 und tkinter erforderlich. Empfohlen: PC/Laptop. Selbsttest: `python magnetischer_fluss.py --test`.

## Untersuchungen

- Vorlagen: nur Flussdichte, nur Spulenfläche, beide Größen, konstanter Fluss trotz Änderung, Drehung der Spule und Änderung aller drei Größen.
- Individuelle Verläufe von B, A und Winkel α: konstant, linear oder quadratisch. Zusätzlich B umgekehrt proportional zu A zur Untersuchung der Kompensation. B₀ ist dann der Anfangswert, B₁ wird nicht benötigt. A bleibt positiv; bei festem Winkel bleibt Φ konstant.
- Start/Pause, Anfang, Zeitregler, Wiedergabegeschwindigkeit. Alle Diagramme bauen sich synchron nur bis zum aktuellen Messzeitpunkt auf. Klick bzw. Ziehen in einem Diagramm setzt den Messzeitpunkt; Umschalt-Klick oder rechte Maustaste setzt den Intervallbeginn.
- Der magnetische Fluss wird als Momentanwert angezeigt, ohne separates Diagramm. Die mittlere Änderungsrate und mittlere Induktionsspannung lassen sich für ein Messintervall numerisch anzeigen; im Spannungsdiagramm ist der Mittelwert rot gepunktet eingezeichnet. Die drei Beiträge zur Induktionsspannung lassen sich einzeln eingeblendet vergleichen.
- Die Flächennormale und der Winkel α sind in der Seitenansicht dargestellt; die grüne Strecke rechts verdeutlicht den Betrag der senkrecht zum Feld projizierten Fläche. Der vorzeichenbehaftete Fluss kann bei α > 90° negativ werden.

## Modell

Für eine Windung gilt Φ = B A cos α. Die Messkonvention des Unterrichtsskripts vor Abschnitt 3.5 lautet U_ind = n dΦ/dt. Die drei Beiträge lauten U_B = n A cos α dB/dt, U_A = n B cos α dA/dt, U_α = −n B A sin α dα/dt (Winkelableitung im Bogenmaß). Der Faktor n zählt die Windungen; Φ bezieht sich auf eine Windung. Für die spätere Lenz'sche Regel wird die orientierte Umlaufspannung mit negativem Vorzeichen definiert.

Homogenes Feld, vollständig durchsetzte ideale Spulenfläche; Seitenansicht mit fester schematischer Tiefe. Die Zahl der gezeichneten Feldlinien ist nur eine qualitative Veranschaulichung. Keine Selbstinduktion, kein Laststrom und keine Rückwirkung. Im inversen Modus folgt die Flussdichte rechnerisch aus der Fläche und kann die Eingabegrenze des Anfangswerts überschreiten.

## Status

8 automatisierte Modell- und Rendering-Testgruppen bestanden. Python vom Nutzer freigegeben. HTML: 2.700 Modell- und Messintervallfälle mit Python verglichen, simulierte DOM-Bedienprüfung bestanden. Echter Browser-/Gerätetest noch offen.
