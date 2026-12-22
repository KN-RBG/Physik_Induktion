# 13 – RLC-Reihenschaltung und Resonanz

Abschnitt 3.10 des Unterrichtsskripts (Siebkette). Python freigegeben; HTML-Praxistest offen.

[HTML-Version im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/13_rlc_reihenschaltung/simulation.html).

## Start

Python 3 mit NumPy, Matplotlib und Tkinter.
`python rlc_reihenschaltung.py` startet die Simulation.
`python rlc_reihenschaltung.py --test` prüft die Modellgleichungen und das Rendering.

## Untersuchungen

- Stelle Frequenz, Scheitelspannung, ohmschen Gesamtwiderstand, Kapazität und Induktivität ein. Beobachte die Scheitelstromstärke, Teilspannungen und Phasenlage.
- Vergleiche kapazitives und induktives Verhalten. Untersuche das Vorzeichen von X_L − X_C anhand des Diagramms und der Spannungszeiger.
- Suche die Resonanzfrequenz durch Klicken in die Frequenzdiagramme oder durch Eingabe. Überprüfe, dass bei Resonanz die Stromstärke maximal, die Impedanz minimal und U_L und U_C gleich groß sind. Aktiviere die Formelanzeige und stelle bei Bedarf die exakte Resonanzfrequenz ein.
- Untersuche bei unterschiedlichen Werten für R, L und C die Lage, Höhe und Breite der Resonanzkurve. Schalte bei Bedarf die Teilspannungen im Zeitdiagramm ein. Die Frequenzdiagramme zoomen standardmäßig um den Resonanzbereich und können auf 10–2000 Hz umgeschaltet werden.

## Modell und Bedienung

Sinusförmiger eingeschwungener Zustand; idealer Kondensator und idealer Induktor mit konstantem ohmschem Gesamtwiderstand einschließlich Wicklungswiderstand. Keine Einschaltvorgänge.
X_L = 2π f L; X_C = 1/(2π f C); X = X_L − X_C; Z = sqrt(R² + X²); Î = Û/Z; φ = atan2(X,R). Resonanz bei f₀ = 1/(2π sqrt(LC)). U_R, U_L und U_C werden als Zeiger mit gemeinsamem Spannungsmaßstab relativ zur horizontalen Stromrichtung dargestellt. Im Zeitdiagramm haben Spannung und Stromstärke getrennte Skalen; die Zeitkurven bauen sich während der Messung auf. Die Frequenzkurven sind theoretische stationäre Kennlinien.
Schieberegler und direkte Zahleneingabe, Start/Pause, Anfang, Zurücksetzen. Die Zeitmarke ist durch Klicken oder Ziehen im Zeitdiagramm einstellbar. Bei 1× läuft eine Periode in zwei realen Sekunden ab. Default L = 44 mH, C = 5 µF ergibt f₀ ≈ 339,32 Hz.
