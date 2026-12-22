# ProbeDeformerMaya

Probe-type mesh deformers (`probeDeformer`, `probeDeformerARAP`) and a Viewport 2.0 native `probeLocator` for Autodesk Maya (2014–2027).

<p align="center">
  <img src="docs/probe-deformer.png" alt="ProbeDeformerMaya" width="620">
</p>

## Installation & Usage / 導入と使い方

1. Download [**`ProbeDeformerMaya-all-platforms.zip`**](https://github.com/shizuo-kaji/ProbeDeformerMaya/releases/latest/download/ProbeDeformerMaya-all-platforms.zip) from [GitHub Releases](https://github.com/shizuo-kaji/ProbeDeformerMaya/releases/latest).
   - GitHub Actions CI builds binaries for **Windows (`.mll`, Maya 2018–2027)**, **macOS (`.bundle`, Maya 2019–2027; Universal `x86_64` + `arm64` for 2024+)**, and **Linux (`.so`, Maya 2018–2027)**.
   - Linux prebuilt `.so` binaries target EL8+ (glibc 2.28+, e.g., Rocky/RHEL 8/9, Ubuntu 20.04+); on older EL7 systems, build from source with `build.py`.
2. Extract the ZIP and drag and drop `install.mel` into the Maya viewport.
   - On Windows, extract to an ASCII-only folder path (spaces are supported, e.g. `C:/MayaPlugins/...`; Maya's module and Python plugin loaders on Windows do not load from paths containing non-ASCII characters).
   - Registers Maya versions (`2014`–`2027`) in a single `.mod` file, clears macOS Gatekeeper quarantine (`com.apple.quarantine`), adds a **Probe** button to the `KajiDeformers` shelf, and opens the bilingual (EN / 日本語) UI.
3. Create or select one or more probes (e.g. **Create Probe Locator**), Shift-select the target mesh, and click **Create probeDeformer** / **Create probeDeformerARAP**.
   - Sample scenes (`examples/*.ma`) can be opened from the **Samples** menu in the UI.
- **Updating**: Extract the new Release ZIP (into a separate folder on Windows to avoid locked `.mll` files) and drag and drop the new `install.mel` into Maya. This updates the `.mod` path, shelf button, and UI (if the old plugin is in use in the current scene, restart Maya once). Alternatively, close Maya and overwrite the existing folder.

> `plug-ins/probeLocator.py` uses Maya Python API 2.0 + Viewport 2.0 `MUIDrawManager` (Legacy Viewport is not required).

### 日本語
1. [GitHub Releases](https://github.com/shizuo-kaji/ProbeDeformerMaya/releases/latest) から [**`ProbeDeformerMaya-all-platforms.zip`**](https://github.com/shizuo-kaji/ProbeDeformerMaya/releases/latest/download/ProbeDeformerMaya-all-platforms.zip) をダウンロードします（GitHub Actions CI が Windows `.mll` / macOS `.bundle` [2024+ Universal] / Linux `.so` をビルドして同梱）。
   - Linux 版バイナリ（`.so`）は EL8 以降（glibc 2.28+）を対象としています（EL7 環境では `build.py` でソースビルドしてください）。
2. ZIP を展開し、`install.mel` を Maya のビューポートにドラッグ＆ドロップするとモジュールが登録されます（macOS の検疫属性も解除されます）。
   - Windows では非 ASCII 文字（日本語フォルダ名など）を含まないパスへ展開してください（スペースは可。例: `C:/MayaPlugins/...`）。
3. `probeLocator` は Viewport 2.0 ネイティブ描画に対応しており、レガシービューポートの有効化は不要です。
   - サンプルシーン（`examples/*.ma`）は UI の **サンプル** メニューから開けます。
- **アップデート方法**: 新しい Release ZIP を展開し（Windows で Maya 起動中は `.mll` ロック回避のため別フォルダへの展開を推奨）、新しい `install.mel` をドラッグ＆ドロップすると `.mod` の参照先・シェルフ・UI が更新されます（現在のシーンで旧ノードを使用中の場合のみ Maya を再起動してください。Maya 終了中なら既存フォルダの上書き展開でも更新できます）。

## Directory Structure

```text
├── include/           # Shared C++ headers (AffineLib, MeshMaya, tetrise, laplacian, distance, ...)
├── src/               # Plugin sources (probeDeformer, probeDeformerARAP)
├── scripts/           # PyMEL-free bilingual UI (ui_probeDeformer.py)
├── plug-ins/          # probeLocator.py (compiled binaries come from GitHub Releases ZIP)
├── icons/             # Shelf icon (probeDeformer.svg)
├── examples/          # Sample scenes (.ma, Maya 2018–2027)
├── docs/              # Screenshot (probe-deformer.png) and demo video (probe-deformer.mp4)
├── CMakeLists.txt     # Cross-platform CMake build (Maya 2016–2027)
├── build.py           # Out-of-tree builder
└── install.mel        # Drag-and-drop Maya module installer
```

## Building from Source / ソースからのビルド

```bash
python -X utf8 build.py --maya 2027
```

## Legacy Usage / 従来の起動方法

Existing scenes and scripts remain compatible (`probeDeformer` `0x00000103`, `probeDeformerARAP` `0x00000104`, `probeLocator` `0x00000111`):

```python
import ui_probeDeformer as ui
ui.UI_ProbeDeformer()
```

## References

- S. Kaji and G. Liu, *Probe-Type Deformers*, Mathematical Progress in Expressive Image Synthesis II, Springer Japan, pp. 63–77, 2015. doi:[10.1007/978-4-431-55483-7_6](https://doi.org/10.1007/978-4-431-55483-7_6)
- S. Kaji and H. Ochiai, *A Concise Parametrization of Affine Transformation*, SIAM Journal on Imaging Sciences, Vol. 9, Issue 3, pp. 1355–1373, 2016. doi:[10.1137/16M1056936](https://doi.org/10.1137/16M1056936)
- AffineLib: https://github.com/shizuo-kaji/AffineLib

## License

MIT License.
