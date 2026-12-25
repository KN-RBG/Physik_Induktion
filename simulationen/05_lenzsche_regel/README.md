# 05 – Lenz’sche Regel

Python- und HTML-Simulation zu Abschnitt 3.5 des Unterrichtsskripts (Kursstufe JG1/JG2).

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Induktion/simulationen/05_lenzsche_regel/simulation.html).

## Start

```bash
python -m pip install numpy matplotlib
python lenzsche_regel.py
```

Python 3 und tkinter erforderlich. Empfohlen: PC/Laptop. Selbsttest: `python lenzsche_regel.py --test`.

## Untersuchungen

- **Leiterstab auf Schienen:** reibungsfreie freie Bewegung mit Anfangsgeschwindigkeit oder gleichförmige Bewegung durch einen äußeren Antrieb. Schalter offen oder geschlossen; Flussdichte, Stablänge, Masse, Anfangsgeschwindigkeit, Gesamtwiderstand und Versuchsdauer einstellbar. Negative Flussdichte oder Geschwindigkeit kehren die Induktionspolung um, nicht aber die bremsende Wirkung.
- **Magnet und Induktionsspule:** Annähern oder Entfernen mit vorgegebener Geschwindigkeit, Nord- oder Südpol zur Spule. Radius und Windungszahl, Magnetlänge, magnetisches Dipolmoment, Nah- und Fernabstand und Gesamtwiderstand einstellbar. Seitenansicht und Blick vom Magneten auf die Spule erläutern Stromrichtung und Feldrichtungen; die magnetische Kraft auf den Magneten wirkt seiner Bewegung entgegen.
- In beiden Fällen Schalter offen/geschlossen vergleichen. Bei offenem Stromkreis entsteht eine Induktionsspannung, aber kein Induktionsstrom und damit keine magnetische Bremskraft.
- Start/Pause, Anfang, Zeitregler und Wiedergabegeschwindigkeit. Klick oder Ziehen im Diagramm setzt den Messzeitpunkt. Die Diagramme bauen sich bis zum aktuellen Zeitpunkt auf. Oberes Diagramm zwischen Induktionsspannung und Geschwindigkeit umschalten; darunter Strom und magnetische Kraft.
- Eine Veränderung der Versuchsbedingungen, auch des Schalters, startet eine neue Messung. Die Geschwindigkeits- bzw. Energiebilanz kann damit für offene und geschlossene Stromkreise verglichen werden.

## Modell

Leiterstab: positive Flussdichte zeigt in die Zeichenebene; positive Geschwindigkeit nach rechts. Die positive Umlaufrichtung ist gegen den Uhrzeigersinn. U_ind = B l v; geschlossen I = U_ind/R und F_mag = −B l I. Für freie Bewegung ergibt sich v(t)=v₀ exp(−(Bl)²t/(mR)); kinetische Energie wird in Joule-Wärme umgesetzt. Bei vorgegebener Geschwindigkeit ersetzt die äußere Arbeit die abgeführte Energie.

Magnet: positive Flächennormale zeigt vom Magneten zur Spule. Positive konventionelle Stromrichtung ist vom Magneten aus gesehen im Uhrzeigersinn. Das äußere Magnetfeld wird durch ein axial verteiltes Dipolmodell angenähert; Φ ist der Fluss pro Windung, U_ind=−n dΦ/dt, I=U_ind/R im geschlossenen Kreis. Die magnetische Kraft auf den Magneten ist F_mag=n I dΦ/dx; damit F_mag v=−RI². Das induzierte Magnetfeld in der Spulenmitte ist μ₀nI/(2r). Die Richtung der Kraft bleibt bei Polwechsel zur Bewegungsrichtung entgegengesetzt.

Idealisierte Schienen, homogenes Feld, rein ohmscher Stromkreis; keine Selbstinduktion, Reibung oder mechanische Rückwirkung beim von außen bewegten Magneten. Magnet- und Feldrichtungen sind schematisch; die Länge der Kraftpfeile ist nicht maßstäblich. Selbstinduktion ist Gegenstand einer späteren Simulation.

## Status

8 automatisierte Modell- und Rendering-Testgruppen bestanden. Python vom Nutzer freigegeben. HTML: 1.488 Modellfälle mit Python verglichen, simulierte DOM-Bedienprüfung bestanden. Damals echter Browser-/Gerätetest noch offen; danach V1.1 geprüft und freigegeben (siehe unten).

## V1.1 – 25.12.2026

Südpol des schematischen Stabmagneten grün (`#21815e`) statt blau; Nordpol weiterhin rot. Die physikalischen Modelle, Feld- und Diagrammfarben, übrige Darstellung und Adressen bleiben unverändert. Python- und HTML-Fassung ausdrücklich zur Veröffentlichung freigegeben.

Regression: 8 Python-Modelltests, 4 Python-Darstellungsprüfungen und 15 Chromium-Browserprüfungen einschließlich beider Magnetpolungen bei 1920 × 1080, 1366 × 768 und 1024 × 768 bestanden. Native Windows-Ausführung nicht erneut geprüft.
