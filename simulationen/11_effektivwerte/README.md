# 11 – Effektivwerte bei Wechselstrom

Simulation zu Abschnitt 3.9 des Unterrichtsskripts (Kursstufe).

[HTML-Version im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/11_effektivwerte/simulation.html). Python freigegeben; HTML-Praxistest offen.

## Start

Python 3 mit NumPy, Matplotlib und Tkinter.
`python effektivwerte.py` startet die Simulation.
`python effektivwerte.py --test` prüft die Modellgleichungen und die grafische Darstellung.

## Untersuchungen

- Vergleiche zwei identische idealisierte ohmsche Lampen bei Gleich- bzw. Wechselspannung. Stelle die Gleichspannung zunächst gleich der Scheitelspannung ein und verändere sie anschließend bis zu annähernd gleicher Helligkeit.
- Beobachte den Aufbau der Spannungs- und Leistungsdiagramme. Obwohl die Wechselspannung beide Vorzeichen annimmt, ist die Momentanleistung am ohmschen Widerstand nicht negativ.
- Blende den Leistungsmittelwert und die Effektivwerte ein. Die Integralfläche unter der Leistungskurve während der ersten Periode zeigt die umgesetzte Energie. Das gleich große Rechteck hat die Höhe der mittleren Leistung und die Breite T.
- Vergleiche Sinus-, Rechteck-, Sägezahn- und Dreieckspannung bei gleicher Scheitelspannung. Frequenz und Widerstand sind ebenfalls einstellbar.

## Bedienung

Schieberegler und direkte Zahleneingabe; Start/Pause, Anfang und Zurücksetzen. Die Zeitmarke ist durch Klicken oder Ziehen im Diagramm einstellbar. Die Schaltflächen für gleiche Scheitelspannung bzw. Effektivspannung dienen zur Kontrolle. Die Mittel- und Effektivwerte sind standardmäßig ausgeblendet. Bei Änderung der Versuchsparameter beginnt eine neue Messung.

## Fachlicher Hintergrund

- Ohmscher Widerstand: I(t) = U(t)/R, P(t) = U²(t)/R.
- Energie pro Periode: W(T) = Integral der Leistung über die Zeit von 0 bis T.
- Mittlere Leistung: P̄ = W(T)/T = U_eff²/R.
- Allgemeiner Effektivwert: U_eff = sqrt[(1/T) ∫ U²(t) dt]; entsprechend I_eff = U_eff/R.
- Effektivwert bei symmetrischem Sinus: Û/√2, Rechteck: Û, Sägezahn und Dreieck: Û/√3.
- Bei U_gleich = U_eff ist die mittlere Leistung in beiden gleichen Widerständen identisch.

Modell: identische, konstante ohmsche Widerstände. Die Lampenhelligkeit ist eine schematische Darstellung der mittleren Leistung auf einer gemeinsamen relativen Skala (größere mittlere Leistung = 100 %). Keine temperaturabhängige Lampenkennlinie, keine thermische Trägheit, kein Flackern. Spannungsformen sind idealisiert und symmetrisch ohne Gleichanteil. Die Mittelwerte beziehen sich auf eine vollständige Periode. Annähernd gleiche Helligkeit wird innerhalb einer relativen Leistungsabweichung von 0,5 % angezeigt.
