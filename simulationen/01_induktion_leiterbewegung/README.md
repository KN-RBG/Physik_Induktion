# 01 – Induktion durch Leiterbewegung

Python-Prototyp für Kapitel 3.1 des Unterrichtsskripts.

## Start

```bash
python -m pip install numpy matplotlib
python induktion_leiterbewegung.py
```

Python 3 und tkinter erforderlich (unter Windows normalerweise in Python enthalten). Empfohlen: PC/Laptop. Selbsttest: `python induktion_leiterbewegung.py --test`.

## Untersuchungen

### Bewegter Leiter
- Flussdichte, Leiterlänge, Geschwindigkeit und Winkel einstellen.
- B > 0: Feld in die Bildebene hinein; negative Werte: Feld aus der Bildebene heraus.
- Vorzeichen der Geschwindigkeit bestimmt Richtung der Querkomponente; α ist der Winkel zur ausgewählten Feldrichtung.
- A ist der obere Kontakt, B der untere; U_ind = φ_A − φ_B.
- Vorzeichen, Ladungstrennung, Lorentzkraft und elektrische Kraft auf Elektronen im Gleichgewicht untersuchen.
- Abhängigkeit von v, B, d und α wählen.

### Bewegte Leiterschleife
- Windungszahl, Schleifenlänge und -breite, Feldbreite, Flussdichte und Geschwindigkeit variieren.
- Start/Pause, Anfang oder Zeitregler und direkte Zeiteingabe; Zeitmarke in einem Diagramm anklicken bzw. ziehen.
- Gelb: Schnittfläche der Schleife mit dem Magnetfeld; A_S(t), Φ(t) pro Windung und U_ind(t) werden synchron angezeigt.
- Bei positiver Flussdichte ist die Spannung beim Eintauchen positiv, entsprechend der Messkonvention des Skripts 3.1. Die gezeigte Klemmenspannung ist bei Feldausrichtung in die Ebene positiv am rechten Anschluss der Messlücke. Bei konsistent orientierter Umlaufspannung gilt Faradays Gesetz mit Minuszeichen.
- Bei v = 0 steht die Schleife teilweise im Feld. Bei negativer Geschwindigkeit erfolgt der Durchlauf von der anderen Seite.
- Die Rechteckimpulse sind eine Idealisierung durch scharfe, homogene Feldgrenzen. An Knickstellen wird die rechtsseitige Ableitung in Zeitrichtung angezeigt. Randfelder, Selbstinduktion und Belastung des idealen Voltmeters fehlen; kein Schleifenstrom.

## Status

7 automatisierte Testgruppen (Formeln, Einheiten, Vorzeichen, Flächenüberdeckung, Stillstand, Flussintegral und Diagramm-Rendering) bestanden. Interaktiver Tk-Praxistest auf Nutzer-PC offen. HTML folgt nach Freigabe.
