# seaday-robot

Seaday uygulaması için 6 saatte bir çalışan tahmin robotu.

Türkiye denizleri (25–42°D, 35–43°K) için NOAA GFS (rüzgar, hamle, CAPE, basınç), NOAA GFS-Wave (dalga)
ve DWD ICON-EU (rüzgar, hamle) verilerini indirir, 0,25° ızgarada tek bir JSON'a yazar ve bu deponun
`veri` dalına koyar.

Veri kaynakları: NOAA (kamu malı), Deutscher Wetterdienst (açık veri, kaynak gösterilerek).
