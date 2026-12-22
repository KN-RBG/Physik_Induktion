# 12 – Widerstand, Kondensator und Spule im Wechselstromkreis

Abschnitt 3.10 des Unterrichtsskripts. Python freigegeben; HTML-Praxistest offen.

[HTML-Version im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/12_wechselstromwiderstaende/simulation.html).

## Start

Python 3 mit NumPy, Matplotlib, Tkinter und Pillow (Matplotlib-Abhängigkeit).
`python wechselstromwiderstaende.py` startet die Simulation.
`python wechselstromwiderstaende.py --test` prüft das Modell und die grafische Darstellung.

## Untersuchungen

- Wähle Widerstand, Kondensator oder Spule. Starte die Messung. Vergleiche Nulldurchgänge und Maxima von Stromstärke und Spannung anhand der mitlaufenden Zeiger und des Zeitdiagramms.
- Ändere die Frequenz bei konstanter Scheitelspannung. Bestimme den Wechselstromwiderstand aus dem Verhältnis der Scheitelwerte. Vergleiche das Frequenzverhalten aller drei Bauteile im logarithmischen Diagramm.
- Untersuche die Abhängigkeit von Kapazität und Induktivität. Blende Formeln und Phasenwinkel zur Kontrolle ein.
- Aktiviere die reale Spule und variiere ihren Wicklungswiderstand. Untersuche den Übergang von der idealen Spule zur zunehmend ohmschen Phasenlage.

## Bedienung

Schieberegler und direkte Zahleneingabe, Start/Pause, Anfang, Zurücksetzen. Die Zeitverläufe bauen sich während der Messung auf. Per Klick oder Ziehen im Zeitdiagramm lässt sich der Messzeitpunkt verändern. Per Klick in das Frequenzdiagramm kann die Frequenz eingestellt werden. Die Wiedergabe ist bewusst verlangsamt (bei 1× eine Periode in zwei realen Sekunden).

## Modell

Sinusförmige Spannung im eingeschwungenen Zustand; keine Einschaltvorgänge.
U(t) = Û sin(ωt), I(t) = Î sin(ωt − φ), φ = φ_U − φ_I.
Î = Û/Z. Für R gilt Z = R, φ = 0; für C gilt Z = 1/(ωC), φ = −90°; für L gilt Z = ωL, φ = +90°. Für die reale Spule gilt Z = sqrt(R_L² + (ωL)²) und φ = arctan(ωL/R_L), mit dem Grenzwert 90° bei R_L = 0. Die Zeitverschiebung Δt = φ/ω ist positiv, wenn der Strom der Spannung nacheilt.
Die Zeiger verwenden getrennte Maßstäbe und dienen der Darstellung der Phase, nicht dem direkten Betragsvergleich zwischen Volt und Ampere. Auch das Zeitdiagramm verwendet getrennte vertikale Skalen; die Stromkurve wird mit etwa zwei Dritteln der dargestellten Spannungsamplitude gezeichnet. Die Frequenzkurven zeigen theoretische stationäre Werte, keine zeitlich aufgezeichnete Messreihe. Eine gemeinsame RLC-Reihenschaltung gehört erst zur Simulation 13.
