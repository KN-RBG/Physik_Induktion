# 04 – Fallender Magnet durch eine Spule

Python- und HTML-Simulation zu Abschnitt 3.3 des Unterrichtsskripts (Kursstufe JG1/JG2).

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Induktion/simulationen/04_fallender_magnet/simulation.html).

## Start

```bash
python -m pip install numpy matplotlib
python fallender_magnet.py
```

Python 3 und tkinter erforderlich. Empfohlen: PC/Laptop. Selbsttest: `python fallender_magnet.py --test`.

## Untersuchungen

- Einzelspule, gegensinnig gewickelte Doppelspule (Reihenschaltung), gleichsinnig gewickelte Doppelspule zum Vergleich.
- Freier Fall mit g = 9,81 m/s² oder vorgegebene konstante Geschwindigkeit. Freier Abstand h zwischen unterem Magnetende und oberem Spulenende beim Start, Anfangsgeschwindigkeit v₀ bzw. konstante Geschwindigkeit v.
- Magnetpolung, Magnetlänge, magnetisches Dipolmoment, Spulenradius, Spulenlänge, Windungszahlen der beiden Spulen und freier Abstand zwischen den Spulen sind einstellbar. Beide Spulen haben die gleiche Geometrie.
- Start/Pause, Anfang, Zeitregler und Wiedergabegeschwindigkeit (voreingestellt 0,25-fach). Klick oder Ziehen im Diagramm setzt den Messzeitpunkt. Fallgeschwindigkeit und Induktionsspannung bauen sich synchron bis zum aktuellen Zeitpunkt auf.
- Bei der Doppelspule können die beiden vorzeichenbehafteten Einzelbeiträge U₁, U₂ angezeigt werden. Die Summe ist die am idealen Voltmeter gemessene Gesamtspannung.
- Vergleiche Spannungsspitzen beim freien Fall und bei konstanter Geschwindigkeit; kehre die Magnetpolung um, untersuche die Doppelspule und variiere den Spulenabstand.

## Modell

Der Magnet wird als schlanker, koaxialer Stab aus gleichmäßig axial verteilten magnetischen Dipolen modelliert. Für einen Punktdipol mit Moment m im Abstand x zur Kreiswindung vom Radius R gilt der Fluss Φ = μ₀ m R² / [2 (R² + x²)^(3/2)]. Die Verteilung über die Magnetlänge wird analytisch integriert; über die Spulenlänge wird der mittlere Fluss pro Windung mit 24-Punkt-Gauß-Legendre-Quadratur bestimmt. Die Ableitung nach der Magnetposition wird analytisch berechnet. Mit der Messkonvention vor der Lenz'schen Regel gilt U = n dΦ/dt = n v dΦ/dz; die Wicklungsrichtung der zweiten Spule legt deren Vorzeichen fest. z ist nach unten positiv und bezieht sich auf die Mitte der ersten Spule.

Ideal unbelastete Spulen, konstantes Magnetmoment, koaxialer Durchgang, keine mechanische Rückwirkung, kein Luftwiderstand. Gegenüber einem realen Magneten endlichen Durchmessers ist das axial verteilte Dipolmodell eine Näherung. Die Querabmessungen der Zeichnung sind schematisch; Feld- bzw. Flussdiagramme werden nicht dargestellt.

## Status

8 automatisierte Modell- und Rendering-Testgruppen bestanden. Python vom Nutzer freigegeben. HTML: 2.196 Modellfälle mit Python verglichen, simulierte DOM-Bedienprüfung bestanden. Damals echter Browser-/Gerätetest noch offen; danach V1.1 geprüft und freigegeben (siehe unten).

## V1.1 – 25.12.2026

Südpol des schematischen Stabmagneten grün (`#21815e`) statt blau; Nordpol weiterhin rot. Die physikalischen Modelle, Feld- und Diagrammfarben, übrige Darstellung und Adressen bleiben unverändert. Python- und HTML-Fassung ausdrücklich zur Veröffentlichung freigegeben.

Regression: 8 Python-Modelltests, 6 Python-Darstellungsprüfungen und 21 Chromium-Browserprüfungen einschließlich beider Magnetpolungen bei 1920 × 1080, 1366 × 768 und 1024 × 768 bestanden. Native Windows-Ausführung nicht erneut geprüft.
