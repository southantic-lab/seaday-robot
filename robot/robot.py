"""Seaday model robotu.

Türkiye kutusu (25-42°D, 35-43°K) için üç bağımsız kaynaktan tahmin indirir, 0,25° ızgaraya oturtur,
tek bir JSON'a yazar. GitHub Actions'ta 6 saatte bir çalışır, çıktı deponun "veri" dalına konur.

  GFS (NOAA, ABD)      : 10 m rüzgar (u, v), hamle (GUST), CAPE (gök gürültüsü riski), deniz seviyesi basıncı
  GFS-Wave (NOAA, ABD) : belirgin dalga yüksekliği, tepe periyodu, dalga yönü
  ICON-EU (DWD, Almanya): 10 m rüzgar (u, v), hamle (VMAX_10M), yıldırım potansiyeli endeksi (LPI_CON_MAX, J/kg)
  Uzun vade (GFS + GFS-Wave): 126–384. saat, 6 saatte bir, 0,5° ızgara (rüzgar, hamle, dalga)

Hepsi kamu malı / açık veri. ECMWF bilerek yok: MET Norway'in dünya geneli verisi zaten ECMWF, bağımsız sayılmaz.

Kullanım: python robot.py cikti.json [--son-saat 120]
Değerler 10 ile çarpılıp tamsayı olarak saklanır (boyut için). Eksik değer: null.
"""
import argparse, datetime as dt, json, sys, time, urllib.request, urllib.error

import eccodes
import numpy as np

KUZEY, GUNEY, BATI, DOGU, ADIM = 43.0, 35.0, 25.0, 42.0, 0.25
NJ = int(round((KUZEY - GUNEY) / ADIM)) + 1   # 33 enlem
NI = int(round((DOGU - BATI) / ADIM)) + 1     # 69 boylam
UA = 'Seaday-robot/0.1 (github actions)'
NOMADS = 'https://nomads.ncep.noaa.gov'
DWD = 'https://opendata.dwd.de/weather/nwp/v1/m/icon-eu/p'


def indir(url, deneme=4):
    for i in range(deneme):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': UA})
            with urllib.request.urlopen(req, timeout=90) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):  # NOMADS henüz yayınlanmamış dosyaya 403 der
                return None
            hata = e
        except Exception as e:  # ağ hatası
            hata = e
        time.sleep(3 * (i + 1))
    raise RuntimeError(f'{url} indirilemedi: {hata}')


def gribler(veri):
    """GRIB2 baytlarından (kısaAd, değerler, düzenli ızgara bilgisi) üretir."""
    import tempfile, os
    with tempfile.NamedTemporaryFile(delete=False, suffix='.grib2') as t:
        t.write(veri)
        yol = t.name
    try:
        with open(yol, 'rb') as f:
            while True:
                g = eccodes.codes_grib_new_from_file(f)
                if g is None:
                    break
                try:
                    ad = eccodes.codes_get(g, 'shortName')
                    deger = eccodes.codes_get_values(g).astype('float64')
                    eksik = eccodes.codes_get(g, 'missingValue')
                    deger[deger == eksik] = np.nan
                    yield ad, deger, g
                finally:
                    eccodes.codes_release(g)
    finally:
        os.unlink(yol)


def duzenli_izgaraya(deger, g):
    """GFS ızgarası: kuzeyden güneye, batıdan doğuya. Bizim düzen: güneyden kuzeye (j), batıdan doğuya (i)."""
    ni, nj = eccodes.codes_get(g, 'Ni'), eccodes.codes_get(g, 'Nj')
    la1 = eccodes.codes_get(g, 'latitudeOfFirstGridPointInDegrees')
    lo1 = eccodes.codes_get(g, 'longitudeOfFirstGridPointInDegrees')
    a = deger.reshape(nj, ni)
    if la1 > KUZEY - 1e-6 or eccodes.codes_get(g, 'jScansPositively') == 0:
        a = a[::-1]
    cikti = np.full((NJ, NI), np.nan)
    j0 = int(round((min(la1, eccodes.codes_get(g, 'latitudeOfLastGridPointInDegrees')) - GUNEY) / ADIM))
    i0 = int(round((lo1 - BATI) / ADIM))
    cikti[max(j0, 0):max(j0, 0) + a.shape[0], max(i0, 0):max(i0, 0) + a.shape[1]] = a[:NJ, :NI]
    return cikti


def kodla(a):
    return [None if np.isnan(x) else int(round(x * 10)) for x in a.ravel()]


# ---------------- GFS ----------------
def gfs_son_kosu():
    simdi = dt.datetime.now(dt.timezone.utc)
    for geri in range(0, 48, 6):
        k = simdi - dt.timedelta(hours=geri)
        k = k.replace(hour=k.hour // 6 * 6, minute=0, second=0, microsecond=0)
        yol = f"{NOMADS}/pub/data/nccf/com/gfs/prod/gfs.{k:%Y%m%d}/{k:%H}"
        if indir(f"{yol}/atmos/gfs.t{k:%H}z.pgrb2.0p25.f120.idx") and indir(f"{yol}/wave/gridded/gfswave.t{k:%H}z.global.0p25.f120.grib2.idx"):
            return k
    raise RuntimeError('Tamamlanmış GFS koşusu bulunamadı')


def gfs_adim(k, saat):
    kutu = f"&subregion=&toplat={KUZEY}&leftlon={BATI}&rightlon={DOGU}&bottomlat={GUNEY}"
    d = f"%2Fgfs.{k:%Y%m%d}%2F{k:%H}"
    atm = (f"{NOMADS}/cgi-bin/filter_gfs_0p25.pl?dir={d}%2Fatmos&file=gfs.t{k:%H}z.pgrb2.0p25.f{saat:03d}"
           "&var_GUST=on&var_UGRD=on&var_VGRD=on&var_CAPE=on&var_PRMSL=on"
           "&lev_surface=on&lev_10_m_above_ground=on&lev_mean_sea_level=on" + kutu)
    dlg = (f"{NOMADS}/cgi-bin/filter_gfswave.pl?dir={d}%2Fwave%2Fgridded&file=gfswave.t{k:%H}z.global.0p25.f{saat:03d}.grib2"
           "&var_HTSGW=on&var_PERPW=on&var_DIRPW=on&lev_surface=on" + kutu)
    alan = {}
    harita = {'10u': 'u', '10v': 'v', 'gust': 'hamle', 'cape': 'cape', 'prmsl': 'basinc', 'swh': 'dalga', 'perpw': 'periyot', 'dirpw': 'dalgaYon'}
    for url in (atm, dlg):
        veri = indir(url)
        if not veri:
            continue
        for ad, deger, g in gribler(veri):
            if ad in harita:
                a = duzenli_izgaraya(deger, g)
                if ad == 'prmsl':
                    a = a / 100.0  # Pa → hPa
                alan[harita[ad]] = a
    return alan


# ---------------- ICON-EU ----------------
def dwd_liste(url):
    import re
    html = (indir(url + '/') or b'').decode('utf-8', 'replace')
    return [x for x in re.findall(r'href="([^"]+)"', html) if not x.startswith('..')]


def icon_son_kosu():
    kosular = sorted(dwd_liste(f'{DWD}/VMAX_10M/r'))
    for r in reversed(kosular):
        adimlar = dwd_liste(f'{DWD}/VMAX_10M/r/{r.rstrip("/")}/s')
        if 'PT120H00M.grib2' in adimlar:
            return r.rstrip('/')
    raise RuntimeError('Tamamlanmış ICON-EU koşusu bulunamadı')


_hucre = None


def icon_hucreleri(r):
    """ICON düzensiz ızgarasındaki her noktanın bizim 0,25° hücremize karşılığı."""
    global _hucre
    if _hucre is None:
        def tek(v):
            veri = indir(f'{DWD}/{v}/r/{r}/s/PT000H00M.grib2')
            return next(gribler(veri))[1]
        la, lo = tek('CLAT'), tek('CLON')
        j = np.rint((la - GUNEY) / ADIM).astype(int)
        i = np.rint((lo - BATI) / ADIM).astype(int)
        ic = (j >= 0) & (j < NJ) & (i >= 0) & (i < NI)
        _hucre = (ic, j[ic] * NI + i[ic])
    return _hucre


def icon_adim(r, saat):
    ic, idx = icon_hucreleri(r)
    alan = {}
    # Yıldırım potansiyeli: adımı bitiren 3 saatin (saatlik dosyalar) hücre içindeki en yüksek değeri
    lpi = np.full(NJ * NI, np.nan)
    for h in range(max(saat - 2, 0), saat + 1):
        veri = indir(f'{DWD}/LPI_CON_MAX/r/{r}/s/PT{h:03d}H00M.grib2')
        if not veri:
            continue
        deger = next(gribler(veri))[1][ic]
        tamam = ~np.isnan(deger)
        m = np.full(NJ * NI, -np.inf)
        np.maximum.at(m, idx[tamam], deger[tamam])
        m[np.isinf(m)] = np.nan
        lpi = np.fmax(lpi, m)
    if not np.all(np.isnan(lpi)):
        alan['lpi'] = lpi.reshape(NJ, NI)
    for v, ad in (('U_10M', 'u'), ('V_10M', 'v'), ('VMAX_10M', 'hamle')):
        veri = indir(f'{DWD}/{v}/r/{r}/s/PT{saat:03d}H00M.grib2')
        if not veri:
            continue
        deger = next(gribler(veri))[1][ic]
        tamam = ~np.isnan(deger)
        top = np.bincount(idx[tamam], weights=deger[tamam], minlength=NJ * NI)
        n = np.bincount(idx[tamam], minlength=NJ * NI).astype(float)
        with np.errstate(invalid='ignore', divide='ignore'):
            alan[ad] = (top / n).reshape(NJ, NI)
    return alan


def calistir(cikti, son_saat):
    sonuc = {'surum': 1, 'uretim': dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'),
             'izgara': {'guney': GUNEY, 'bati': BATI, 'adim': ADIM, 'ni': NI, 'nj': NJ, 'carpan': 10},
             'kaynaklar': {}}
    saatler = list(range(0, son_saat + 1, 3))

    for ad, kosu_bul, adim_al, zaman in (
        ('gfs', gfs_son_kosu, gfs_adim, lambda k: k),
        ('icon', icon_son_kosu, icon_adim, lambda r: dt.datetime.fromisoformat(r.replace('%3A', ':')).replace(tzinfo=dt.timezone.utc)),
    ):
        try:
            k = kosu_bul()
            t0 = zaman(k)
            kaynak = {'kosu': t0.isoformat(timespec='minutes'), 'zamanlar': [], 'alanlar': {}}
            for s in saatler:
                alan = adim_al(k, s)
                if not alan:
                    continue
                kaynak['zamanlar'].append((t0 + dt.timedelta(hours=s)).strftime('%Y-%m-%dT%H:%MZ'))
                for a, deger in alan.items():
                    kaynak['alanlar'].setdefault(a, []).append(kodla(deger))
                if ad == 'gfs':
                    time.sleep(0.6)  # NOMADS: dakikada 120 istekten az
            sonuc['kaynaklar'][ad] = kaynak
            print(f'{ad}: koşu {kaynak["kosu"]}, {len(kaynak["zamanlar"])} adım, alanlar {list(kaynak["alanlar"])}', file=sys.stderr)
        except Exception as e:  # bir kaynak çökerse diğeri yine yazılsın
            sonuc['kaynaklar'][ad] = {'hata': str(e)}
            print(f'{ad}: HATA {e}', file=sys.stderr)

    # Uzun vade: f384'ü yayınlanmış en yeni GFS koşusu, 0,5° (her ikinci hücre), 6 saatte bir
    try:
        simdi = dt.datetime.now(dt.timezone.utc)
        k = None
        for geri in range(0, 48, 6):
            a = simdi - dt.timedelta(hours=geri)
            a = a.replace(hour=a.hour // 6 * 6, minute=0, second=0, microsecond=0)
            yol = f"{NOMADS}/pub/data/nccf/com/gfs/prod/gfs.{a:%Y%m%d}/{a:%H}"
            if indir(f"{yol}/atmos/gfs.t{a:%H}z.pgrb2.0p25.f384.idx") and indir(f"{yol}/wave/gridded/gfswave.t{a:%H}z.global.0p25.f384.grib2.idx"):
                k = a
                break
        if k is None:
            raise RuntimeError('f384 yayınlanmış koşu yok')
        uzun = {'kosu': k.isoformat(timespec='minutes'),
                'izgara': {'guney': GUNEY, 'bati': BATI, 'adim': ADIM * 2, 'ni': (NI + 1) // 2, 'nj': (NJ + 1) // 2, 'carpan': 10},
                'zamanlar': [], 'alanlar': {}}
        for s in range(126, 385, 6):
            alan = gfs_adim(k, s)
            time.sleep(0.6)
            if not alan:
                continue
            uzun['zamanlar'].append((k + dt.timedelta(hours=s)).strftime('%Y-%m-%dT%H:%MZ'))
            for a in ('u', 'v', 'hamle', 'dalga'):  # eksik alan boş katmanla doldurulur, sıra kaymasın
                uzun['alanlar'].setdefault(a, []).append(kodla(alan[a][::2, ::2]) if a in alan else [None] * uzun['izgara']['ni'] * uzun['izgara']['nj'])
        sonuc['uzun'] = uzun
        print(f'uzun: koşu {uzun["kosu"]}, {len(uzun["zamanlar"])} adım', file=sys.stderr)
    except Exception as e:
        sonuc['uzun'] = {'hata': str(e)}
        print(f'uzun: HATA {e}', file=sys.stderr)

    if not any('zamanlar' in v for v in sonuc['kaynaklar'].values()):
        raise SystemExit('Hiçbir kaynak indirilemedi')
    with open(cikti, 'w') as f:
        json.dump(sonuc, f, separators=(',', ':'))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('cikti')
    p.add_argument('--son-saat', type=int, default=120)
    a = p.parse_args()
    calistir(a.cikti, a.son_saat)
