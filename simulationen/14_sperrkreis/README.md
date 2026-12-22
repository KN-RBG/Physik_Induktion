# 14 – Sperrkreis und Parallelresonanz

Kapitel 3.10, Kursstufe. Python freigegeben, HTML verfügbar; HTML-Praxistest offen.

[HTML-Version öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/14_sperrkreis/simulation.html).

## Start

[Python-Datei herunterladen](sperrkreis.py). Voraussetzungen: Python 3, Tkinter, NumPy, Matplotlib, Pillow. Start mit `python sperrkreis.py`; Selbsttest: `python sperrkreis.py --test`.

## Untersuchungen

- Drei-Lampen-Versuch: Lampe 1 im gemeinsamen Anschluss, Lampe 2 im kapazitiven Zweig, Lampe 3 im induktiven Zweig. Frequenz, Scheitelspannung, Kapazität, Induktivität und Widerstände mit Schiebereglern oder Eingabefeldern verändern.
- Zeitverlauf der drei Stromstärken, gemeinsames Stromzeigerdiagramm mit der Spannung am Parallelzweig als Phasenreferenz, Scheinwiderstand der gesamten Schaltung und Frequenzgang der Scheitelstromstärken.
- Das Zeitdiagramm baut sich beim Start auf. Zeit und Frequenz sind auch durch Klick auf die entsprechenden Diagramme einstellbar. Formeln und charakteristische Frequenzen können eingeblendet werden.
- Im idealen Lampenversuch bleiben alle drei Lampensymbole sichtbar. Die Lichtsignale stellen die Stromstärken schematisch dar; die Zweiglampen sind verlustfreie virtuelle Stromanzeigen und der Wicklungswiderstand entfällt. Beim Umschalten wird automatisch die ideale Resonanzfrequenz eingestellt. Bei f₀ = 1/(2π√(LC)) sind die Zweigströme gleich groß und gegenphasig; der Gesamtstrom verschwindet (L1 dunkel, L2 und L3 leuchten bei nicht verschwindender Quellspannung gleich hell) und der Scheinwiderstand divergiert.
- Im realen Lampenversuch sind die Zweigwiderstände und der Wicklungswiderstand berücksichtigt. Die Sperrfrequenz f_S ist die Frequenz des Maximums des Scheinwiderstands (bzw. des Minimums des Gesamtstroms bei konstanter, von null verschiedener Quellspannung); sie kann von f₀ abweichen. Falls im Bereich 10–2000 Hz kein inneres Maximum liegt, wird dies angezeigt.
- Im realen Modell sind die Lampen konstante ohmsche Widerstände. Ihre Helligkeit wird nur schematisch aus der mittleren Leistung P = R·Î²/2 auf einer gemeinsamen, bei feststehenden übrigen Parametern frequenzunabhängigen Skala dargestellt. Eine reale Glühlampenkennlinie oder Einschaltvorgänge sind nicht modelliert.

## Arbeitsblattidee

Frequenz unterhalb, bei und oberhalb der Sperrfrequenz einstellen. Helligkeit der Lampen und Stromstärken vergleichen, mit den Zeigern erklären. Danach Verluste verändern und das reale mit dem idealen Modell vergleichen. Bei Variation von L und C die Resonanzfrequenz bestimmen und mit der theoretischen Formel vergleichen.
