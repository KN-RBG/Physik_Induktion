# 09 – Energie des Magnetfeldes

Simulation für Kapitel 3.7 des Unterrichtsskripts (Kursstufe).

[HTML-Version im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/09_energie_magnetfeld/simulation.html). Python freigegeben; HTML-Praxistest offen.

## Start

`python -m pip install numpy matplotlib` (Tkinter muss verfügbar sein).
Danach `python energie_magnetfeld.py` ausführen.
Modell- und Renderingtests: `python energie_magnetfeld.py --test`.

## Untersuchungen

- **Aufbau des Magnetfeldes:** Gleichspannungsquelle, Spulenwiderstand und Induktivität. Vergleiche die Leistung der Quelle mit der Heizleistung und der Leistung zum Aufbau des Feldes. Setze den Spulenwiderstand auf null, um die ideale Spule zu untersuchen.
- **Abbau des Magnetfeldes:** Die Quelle ist getrennt, der Strom fließt durch einen geschlossenen Entladekreis mit Spulen- und Entladewiderstand. Die Anfangsstromstärke wird unabhängig gewählt. Die Feldenergie wird vollständig in Wärme umgewandelt; die Aufteilung hängt von den Widerständen ab.
- **Gespeicherte Energie und Energiedichte:** Variiere Stromstärke und Induktivität. Wechsle zwischen Auftragung über I und I². Untersuche das idealisierte homogene Feld einer langen Spule mit gegebenem Feldvolumen und relativer Permeabilität.

## Bedienung

Schieberegler und direkte Zahleneingabe (Dezimalkomma oder Dezimalpunkt).
Start/Pause, Zeitregler und Zurücksetzen; die dynamischen Diagramme bauen sich bis zum aktuellen Zeitpunkt auf. Der Integrationsbeginn t₁ kann unabhängig bis zur aktuellen Zeit gewählt werden. Die schattierte Fläche zeigt die aufgenommene bzw. abgegebene Feldenergie im Intervall. Auf Wunsch lässt sich eine Mittelpunkt-Rechtecksumme zur näherungsweisen Integration zuschalten. Die Energiebalken in der Schaltung sind auf das Maximum im gewählten Messintervall bezogen.

## Fachlicher Hintergrund

- E_mag = ½ L I².
- Aufbau: P_auf = L I dI/dt, P_Q = R_Sp I² + P_auf.
- Abbau: P_ab = U_ind I = −L I dI/dt = (R_Sp + R_a) I².
- Integral der Feldleistung: E_mag(t) − E_mag(t₁) beim Aufbau bzw. E_mag(t₁) − E_mag(t) beim Abbau.
- Energieerhaltung: W_Q = E_mag + Q_Sp (Aufbau); E_mag,0 = E_mag + Q_Sp + Q_a (Abbau). Q steht hier für Wärmeenergie.
- Energiedichte: ρ_mag = E_mag/V = B²/(2 μ₀ μᵣ).

Das Modell benutzt eine konstante Induktivität, lineares magnetisches Material, ideale Leitungen und einen analytisch gelösten RL-Kreis. Im statischen Modus wird B aus L, I, V und μᵣ unter Annahme eines homogenen Feldes hergeleitet; keine unabhängige Wicklungsgeometrie, keine Sättigung, keine Hysterese oder Streufelder. Die Schaltbilder sind schematisch und nicht als praktische Schaltungsanleitung gedacht.
