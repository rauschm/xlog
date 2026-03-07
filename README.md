# xlog
Ein C++-Datentyp der ein LNS (logarithmic number system) bereitstellt. Damit sind Berechnungen mit extrem großen Werten möglich.

Gespeichert wird der **natürliche Logarithmus** einer Zahl in einem **double**. Der Wertebereich geht damit von 0 bis ca. 10^(10^307). Es sind also nur **positive** Zahlen möglich, was aber für Kombinatorik-Berechnungen ausreicht.

Zur Verfügung stehen die Grundrechenarten, Potenzierung, Fakultät, Binomialkoeffizient, Vergleiche und Ausgabe. Während Multiplikation und Division ausgesprochen schnell sind, gehen Addition und Subtraktion nicht so schnell. Deshalb steht für Addition und Subtraktion auch jeweils noch eine Mengen-Operation (std::cector<xlog>) zur Verfügung, da das schneller als die Einzel-Operationen ist.

Bei Divisionen durch Null sowie beim Unterschreiten (negativ) oder Überschreiten des Wertebereichs wird eine Floating-Point-Exception ausgelöst, die zum sofortigem Programmabbruch führt.
