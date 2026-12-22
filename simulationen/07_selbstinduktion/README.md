# 07 – Selbstinduktion beim Ein- und Ausschalten

## HTML-Version

[Simulation im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/07_selbstinduktion/simulation.html)

HTML-Version mit denselben Versuchsanordnungen, unabhängiger Tangente und analytischem Modell. JavaScript-Modelltests bestanden; interaktiver Browsertest auf Zielgeräten offen.

## Python-Version

```bash
python -m pip install numpy matplotlib
python selbstinduktion.py
```

Python mit Tkinter ist erforderlich.

## Bedienung

- Untersuchung **Einschalten**, **Ausschalten** (Spule zuvor stationär bestromt) oder **Ein- und Ausschalten** auswählen. Im kombinierten Versuch kann der Ausschaltzeitpunkt eingestellt werden.
- Quellenspannung, Induktivität, ohmschen Spulenwiderstand und Parallelwiderstand einstellen. Schieberegler und direkte Zahleneingabe (Enter) sind möglich.
- Start/Pause, Anfang, Zeitlupe und Zeitmarke (im Spannungsdiagramm bzw. bei ausgeschalteter Tangente in beiden Diagrammen) verwenden. Die Kurven werden nur bis zum aktuellen Messzeitpunkt gezeichnet.
- Tangente und Steigungsdreieck im Stromdiagramm zuschalten. Den Tangentenpunkt unabhängig vom Messzeitpunkt über den Schieberegler/das Eingabefeld oder durch Anklicken/Ziehen auf der bereits gezeichneten Stromkurve auswählen. Der Punkt bleibt während der Wiedergabe fest; bei einem noch nicht erreichten Zeitpunkt erscheint die Tangente erst, sobald die Kurve ihn erreicht. Unter dem Stromdiagramm stehen Zeit, Stromstärke und Steigung am Tangentenpunkt. Direkt am Umschaltpunkt wird die rechtsseitige Ableitung angezeigt.
- Die zusätzlichen Spannungen (Spulenklemmenspannung und Spannungsabfall am ohmschen Spulenwiderstand) lassen sich ausblenden.

## Modell und Vorzeichen

Die reale Spule besteht aus idealer Induktivität L und einem in Reihe liegenden Widerstand R_Sp. Sie liegt parallel zum ohmschen Widerstand R_2. Beim Einschalten sind beide Zweige mit der idealen Gleichspannungsquelle verbunden. Beim Öffnen des Schalters ist die Quelle getrennt; die beiden Zweige bilden einen geschlossenen Entladestromkreis. Der Spulenstrom ist stets stetig beim Umschalten, der Strom im Parallelzweig ändert dabei seine Richtung.

Positive Stromrichtungen beziehen sich auf den oberen zum unteren Knoten. Die Selbstinduktionsspannung ist die orientierte elektromotorische Kraft U_ind = −L dI_Sp/dt; sie darf nicht mit der Klemmenspannung U_Sp = R_Sp I_Sp − U_ind gleichgesetzt werden. Beim Ausschalten gilt U_Sp = −R_2 I_Sp. Die Zeitkonstanten lauten τ_ein = L/R_Sp und τ_aus = L/(R_Sp + R_2).

Das Modell benutzt die analytischen RL-Lösungen und nimmt konstante Induktivität und Widerstände, einen idealen Schalter und eine ideale Gleichspannungsquelle an. Kein vollständig unterbrochener Entladestromkreis, keine parasitären Kapazitäten, kein Funkenüberschlag oder magnetische Sättigung. Ein großer R_2 zeigt im Idealmodell hohe Abschaltspannungen; keine reale Hochspannungsanordnung.

## Prüfung

```bash
python selbstinduktion.py --test
```

Zehn automatische Modell- und Darstellungstests bestanden. Python-Version freigegeben.
