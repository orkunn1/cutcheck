# cutcheck

CRISPR düzenlemesi sonrası alınan amplikon dizileme okumalarını (FASTQ veya FASTA) kesim noktası çevresinde hizalayıp **WT**, **HDR / Hedef**, **NHEJ Frameshift**, **NHEJ In-frame** ve **Substitution** oranlarını çıkaran küçük bir Python aracı.

## Neyi çözer?

Deney sonrası elinde yüzlerce/binlerce kısa okuma olduğunda, bunların kaçında gerçekten istediğin onarımın (HDR / Prime Editing) gerçekleştiğini, kaçında çerçeve kayması (knockout) veya çerçeve içi indel oluştuğunu ve kesim noktası dışındaki rastgele okuma hatalarının oranı şişirip şişirmediğini hızlıca görmek için yazıldı.

## Kurulum

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"
```

## Kullanım

Örnek veri üretip analiz et:

```bash
cutcheck demo --output-dir .
cutcheck analyze \
  --reads sample_reads.fastq \
  --config sample_config.json \
  --output-dir results
```

Argümansız `python3 cutcheck.py` çalıştırmak da demo analizini `results/` klasörüne yazar.

Kendi verinle çalıştırmak için:

```bash
cutcheck analyze \
  --reads okumalar.fastq \
  --amplicon referans.fasta \
  --guide GTAACGGCAGACTTCTCCAC \
  --expected hedef_onarim.fasta \
  --window 10 \
  --min-q 20 \
  --output-dir results
```

Çıktılar: `summary.csv`, `indel_histogram.csv`, `cutcheck_report.md`, `outcome_breakdown.png` ve `indel_spectrum.png`.

## Örnek grafikler

Demo `HBB` amplikon verisi (250 okuma) üzerindeki çıktılar:

![Düzenleme Sonuç Dağılımı](outcome_breakdown.png)
![İndel Boyut Spektrumu](indel_spectrum.png)

## Test

```bash
pytest -v
```

## Lisans

MIT
