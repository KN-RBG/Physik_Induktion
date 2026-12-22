# 06 – Wirbelstrombremse und Waltenhofen’sches Pendel

## HTML-Version

[Simulation im Browser öffnen](https://kn-rbg.github.io/Physik_Induktion/simulationen/06_wirbelstrombremse/simulation.html)

Die HTML-Version enthält dieselben Versuchsanordnungen, Parameter und das numerische Modell wie Python. JavaScript-Modelltests bestanden; interaktiver Browsertest auf Zielgeräten offen.

## Python-Version

```bash
python -m pip install numpy matplotlib
python wirbelstrombremse.py
```

Python mit Tkinter ist erforderlich. Start/Pause, Anfang und Zeitschieberegler stehen zur Verfügung; die Diagramme bauen sich während des Versuchs auf. Zahlenwerte lassen sich mit Schiebereglern oder direkt per Eingabe (Enter) einstellen.

## Untersuchungen

- **Pendel:** massive und geschlitzte Platte unter gleichen Bedingungen vergleichen; Magnetfeld ein- und ausschalten; Auslenkung, horizontale Geschwindigkeit und Bremskraft bzw. Joule-Wärme beobachten.
- **Geradlinig bewegte Platte:** mit einer Anfangsgeschwindigkeit frei in ein begrenztes Magnetfeld hineinlaufen lassen. Geschwindigkeit, Bremskraft und Joule-Wärme untersuchen. Bei starker Bremswirkung kann die Platte schon vor bzw. im Feldbereich nahezu zum Stillstand kommen. Die Versuchsdauer ist einstellbar.
- Flussdichte und Feldrichtung, Randübergang, Plattenabmessungen, Anzahl der Teilstreifen, Material und bewegte Masse verändern. Die bewegte Gesamtmasse ist unabhängig von der Plattengeometrie einstellbar. Bei N Teilstreifen gibt es N−1 Schlitze.
- Die gestrichelte Vergleichskurve zeigt die jeweils andere Plattenform unter gleichen Bedingungen. Im geradlinigen Versuch starten beide Varianten mit gleicher Anfangsgeschwindigkeit. Der Ausschnitt der Versuchsskizze wird bei Bedarf vergrößert, wenn die Platte nach rechts weiterläuft.

## Modellgrenzen

Das senkrechte Magnetfeld ist in vertikaler Richtung homogen, in horizontaler Richtung begrenzt und mit einem glatten Randübergang versehen. Die massive Platte wird durch eine effektive Stromschleife, die geschlitzte Platte durch mehrere schmalere unabhängige Ersatzschleifen modelliert. Die eingezeichneten Strompfade sind qualitativ zu verstehen; sie sind keine berechnete zweidimensionale Stromdichteverteilung. Selbstinduktion, magnetische Rückwirkung auf das vorgegebene Feld, Luft- und Lagerreibung sowie Erwärmungsabhängigkeiten der Leitfähigkeit werden vernachlässigt. Die Platte bleibt im Modell aufrecht; das Pendel wird durch eine Punktmasse mit horizontaler magnetischer Bremskraft beschrieben.

Die magnetische Kraft wirkt entgegen der horizontalen Geschwindigkeit. Die mechanische Energie geht beim Pendel in Joule-Wärme über; bei der freien geradlinigen Bewegung gilt entsprechend m a_x = F_mag und E_kin + Q = E_kin,0. Es gibt keinen externen Antrieb. Das Modell eignet sich für qualitative und modellinterne quantitative Vergleiche, nicht zur präzisen Vorhersage eines realen Schulversuchs.

## Prüfung

```bash
python wirbelstrombremse.py --test
```

Zehn automatische Modell- und Darstellungstests bestanden; Python-Version freigegeben.
