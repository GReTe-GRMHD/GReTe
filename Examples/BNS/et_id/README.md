# Examples/BNS/et_id: BNS initial data (downloaded, not tracked)

The BNS parameter files read `et_id/G2_I12vs12_D4R33T21_45km.resu`, an
equal-mass LORENE Bin_NS configuration (Gamma = 2, separation 45 km). It
is not stored in this repository. Download it from the
[Einstein Toolkit BNS gallery](https://einsteintoolkit.org/gallery/bns/index.html):

```bash
cd Examples/BNS/et_id
curl -LO https://einsteintoolkit.org/gallery/bns/G2_I12vs12_D4R33T21_45km.resu.xz
unxz G2_I12vs12_D4R33T21_45km.resu.xz
sha256sum G2_I12vs12_D4R33T21_45km.resu
# 6517e40a1847822fd031b36207de78820339a9a7b4cbba537f921d4488553e96
```

Only the converter (`Tools/LoreneToAMReX`) and the LORENE smoke test read
this file; the evolution starts from the checkpoint the converter writes.

The data come from LORENE ([lorene.obspm.fr](https://lorene.obspm.fr/)).
When you use it, cite the binary neutron star papers listed on
[lorene.obspm.fr/data/binNS.html](https://lorene.obspm.fr/data/binNS.html).
