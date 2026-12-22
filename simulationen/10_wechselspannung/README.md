# 10 – Erzeugung sinusförmiger Wechselspannung

Simulation zu Abschnitt 3.8 des Unterrichtsskripts (Kursstufe).

[HTML-Version im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/10_wechselspannung/simulation.html). Python freigegeben; HTML-Praxistest offen.

## Start

Python 3 mit NumPy, Matplotlib und Tkinter.
`python wechselspannung.py` startet die Simulation.
`python wechselspannung.py --test` prüft das Modell und die grafische Darstellung.

## Untersuchungen

- Beobachte eine rechteckige Leiterschleife im homogenen Magnetfeld: Blick entlang der Drehachse und räumliche Parallelprojektion. Die Leiterstücke 1 (rot) und 2 (blau) verlaufen parallel zur Drehachse.
- Blende die Projektion der Schleifenfläche und/oder die Geschwindigkeitskomponenten ein. Die grüne Strecke der Flächenprojektion stellt den Betrag dar, der vorzeichenbehaftete Wert steht oben. Der angegebene Geschwindigkeitsanteil ist die y-Komponente am Leiterstück 2.
- Das Zeigerdiagramm zeigt die senkrechte Projektion des Spannungszeigers; die Spannungskurve wächst bis zur aktuellen Zeit. Das Flussdiagramm pro Windung kann optional zugeschaltet werden.
- Verändere Windungszahl n, Flussdichte B, Leiterlänge d, Schleifenbreite 2r und Drehfrequenz f. Bestimme Scheitelspannung und Periodendauer. Die Geometrie in den Schaubildern ist schematisch und nicht maßstabsgetreu.

## Bedienung

Start/Pause, Anfang, Zeitregler und direkte Zahleneingabe. Klick oder Ziehen im Diagramm verändert den Messzeitpunkt. Mit −45° und +45° wird die Drehstellung um jeweils eine Achtelperiode verändert, innerhalb der gewählten Messdauer. Die horizontale Achse kann als Zeit t oder Winkel α im Bogenmaß beschriftet werden. Wiedergabegeschwindigkeit und Anzahl der Perioden sind einstellbar. Bei Änderung der Versuchsparameter beginnt eine neue Messung.

## Fachlicher Hintergrund

- ω = 2πf, T = 1/f, α = ωt.
- Rechteckige Schleife: A = 2rd; v = ωr. Die vorzeichenbehaftete Projektion der Fläche ist A_⊥ = A cos α.
- Bewegungsinduktion: U_ind = 2nBdv sin α.
- Allgemeines Induktionsgesetz: Φ = BA cos α, U_ind = −n dΦ/dt = nBAω sin α.
- Beide Ansätze liefern die Scheitelspannung Û = nBAω.
- Bei α = 0 beziehungsweise π ist der Betrag des Flusses maximal und die induzierte Spannung null; bei π/2 bzw. 3π/2 ist der Fluss null und der Spannungsbetrag maximal.

Gleichförmige Rotation im homogenen, zeitlich konstanten Feld; offene Messspannung bei idealisierten Windungen, keine Last, keine Rückwirkung oder Verluste. Die räumliche Darstellung zeigt eine Windung stellvertretend für n Windungen; keine konstruktive Darstellung von Schleifringen oder Generatorlagern.
