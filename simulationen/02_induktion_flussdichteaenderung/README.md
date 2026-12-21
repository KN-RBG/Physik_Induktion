# 02 – Induktion durch Flussdichteänderung

Python- und HTML-Simulation für Kapitel 3.2 des Unterrichtsskripts.

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Induktion/simulationen/02_induktion_flussdichteaenderung/simulation.html).

## Start

```bash
python -m pip install numpy matplotlib
python induktion_flussdichteaenderung.py
```

Python 3 und tkinter erforderlich. Empfohlen: PC/Laptop. Selbsttest: `python induktion_flussdichteaenderung.py --test`.

## Untersuchungen

- Erregerspule (Windungszahl, Länge, relative Permeabilität) und Induktionsspule (Windungszahl, Fläche) variieren.
- Lineare Stromrampe mit kurzer Haltephase vor und nach der Rampe; Rampendauer, Anfangs- und Endstrom einstellen. Weitere Stromverläufe: konstant, Sinus (Gleichanteil und Amplitude), Dreieck und frei (fünf gleichmäßig verteilte Stromstützwerte).
- Start/Pause, Anfang, Zeitregler und Wiedergabegeschwindigkeit. I_err(t), B(t), U_ind(t) werden synchron und nur bis zum aktuellen Messzeitpunkt dargestellt.
- Klick in einem Diagramm setzt den Messzeitpunkt; Umschalt-Klick bzw. rechte Maustaste setzt den Intervallbeginn. Beide Zeitpunkte sind direkt einstellbar. Sekante, Steigungsdreieck und Tangente optional einblenden. Bei der linearen Stromrampe wird das Messintervall auf den tatsächlichen Änderungsabschnitt begrenzt: Vor der Rampe erscheint kein Steigungsdreieck, nach der Rampe bleibt es auf die Rampe beschränkt.
- Vergleich von momentaner Änderungsrate und mittlerer Änderungsrate im Messintervall. Untersuche insbesondere die Abhängigkeit von der Rampendauer, der Induktionswindungszahl und der Spulenfläche.

## Modell

B = μ₀ μᵣ n_err I_err / l_err; positive Induktionsspannung bei zunehmendem B entsprechend der Messkonvention des Unterrichtsskripts (Polung durch dargestellte Anschlüsse). U_ind = n_ind A dB/dt. Bei inneren Knickstellen wird die rechtsseitige Ableitung angezeigt, am Versuchsende die linksseitige. Lange ideale Erregerspule, homogenes Innenfeld, Induktionsspule vollständig innerhalb des Feldes; lineare effektive Permeabilität ohne Sättigung, keine Belastung durch das ideale Voltmeter, keine Selbstinduktion oder Rückwirkung. Spulenwindungen und Abmessungen sind schematisch gezeichnet.

## Status

8 automatisierte Testgruppen (Formeln und Einheiten, Skalierung, Vorzeichen, Stromverläufe, Sekantenmessung, Flussintegral, fortlaufender Diagrammaufbau, Rendering) bestanden. Python vom Nutzer freigegeben. HTML: 4.617 Modell- und Sekantenfälle mit Python verglichen, simulierte DOM-Bedienprüfung bestanden. Echter Browser-/Gerätetest noch offen.
