# 01 – Induktion durch Leiterbewegung

Simulation für Kapitel 3.1 des Unterrichtsskripts. [HTML-Version öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/01_induktion_leiterbewegung/simulation.html).

## Start

```bash
python -m pip install numpy matplotlib
python induktion_leiterbewegung.py
```

Python 3 und tkinter erforderlich (unter Windows normalerweise in Python enthalten). Empfohlen: PC/Laptop. Selbsttest: `python induktion_leiterbewegung.py --test`.

## Untersuchungen

### Bewegter Leiter
- Flussdichte, Leiterlänge und Geschwindigkeit einstellen.
- B > 0: Feld in die Bildebene hinein; negative Werte: Feld aus der Bildebene heraus.
- Das Vorzeichen der Geschwindigkeit bestimmt die Richtung entlang der Schienen; Bewegungs- und Feldrichtung sind stets senkrecht zueinander.
- A ist der obere Kontakt, B der untere; U_ind = φ_A − φ_B.
- Vorzeichen, Ladungstrennung, Lorentzkraft und elektrische Kraft auf Elektronen im Gleichgewicht untersuchen.
- Abhängigkeit von v, B und d wählen.
- Start/Pause und Anfang: Leiterstab bewegt sich zwischen 0 und 60 cm auf ruhenden Metallschienen. Geschwindigkeit und Richtung folgen v; bei v = 0 bleibt der Leiter stehen.
- Position per Schieberegler bzw. Zahleneingabe einstellen. Am Ende der Messstrecke oder bei Pause wird die Darstellung angehalten (die eingestellte Geschwindigkeit bleibt als Modellparameter erhalten).

### Bewegte Leiterschleife
- Windungszahl, Schleifenlänge und -breite, Feldbreite, Flussdichte und Geschwindigkeit variieren.
- Gleichförmige oder gleichmäßig beschleunigte Bewegung auswählen. Im beschleunigten Modus ist die Geschwindigkeitsvorgabe die Anfangsgeschwindigkeit v₀; a ist eine konstante, vorzeichenbehaftete Beschleunigung. Negative Beschleunigung kann zur Richtungsumkehr führen. Bei v₀ = 0 bestimmt a die Startrichtung.
- Start/Pause, Anfang oder Zeitregler und direkte Zeiteingabe; Zeitmarke in einem Diagramm anklicken bzw. ziehen. Die Kurven werden nur bis zum aktuellen Zeitpunkt gezeichnet. Änderungen an Versuchsparametern beginnen eine neue Messung.
- Gelb: Schnittfläche der Schleife mit dem Magnetfeld; A_S(t) und U_ind(t) werden synchron angezeigt. Aktuelle Geschwindigkeit v(t) numerisch ablesen.
- Bei positiver Flussdichte ist die Spannung beim Eintauchen positiv, entsprechend der Messkonvention des Skripts 3.1. Die gezeigte Klemmenspannung ist bei Feldausrichtung in die Ebene positiv am rechten Anschluss der Messlücke. Bei konsistent orientierter Umlaufspannung gilt Faradays Gesetz mit Minuszeichen.
- Bei v₀ = 0 und a = 0 steht die Schleife teilweise im Feld. Bei negativer Anfangsgeschwindigkeit (oder negativer Beschleunigung aus der Ruhe) beginnt der Durchlauf von rechts. Der Versuch endet am gegenüberliegenden Rand der Messstrecke oder nach Rückkehr zum Ausgangsrand.
- Die Spannungssprünge sind eine Idealisierung durch scharfe, homogene Feldgrenzen. Bei gleichförmiger Bewegung entstehen Rechteckimpulse, bei konstanter Beschleunigung lineare Spannungsverläufe während des Ein- und Austauchens. An Knickstellen wird die rechtsseitige Ableitung in Zeitrichtung angezeigt. Randfelder, Selbstinduktion und Belastung des idealen Voltmeters fehlen; kein Schleifenstrom.

## Status

11 automatisierte Testgruppen (einschließlich beschleunigter Bewegung, Flussintegral, schrittweisem Kurvenaufbau und Diagramm-Rendering) bestanden. Python vom Nutzer freigegeben. HTML: 2781 Python/JavaScript-Vergleichsfälle und simulierte DOM-Bedienprüfung bestanden. Browser-Praxistest offen.
