# -*- coding: utf-8 -*-
from __future__ import print_function, division, unicode_literals

"""
PyMEL-free bilingual (EN / JP) UI for ProbeDeformer plugins (Maya 2014 - 2027).

Legacy usage:
    import ui_probeDeformer as ui
    ui.UI_ProbeDeformer()
"""

import os
import maya.cmds as cmds
import maya.mel as mel

DEFORMER_TYPES = ["probeDeformer", "probeDeformerARAP"]
OPT_LANG = "kaji_maya_ui_lang"

_TEXT = {
    "en": {
        "title": "Probe Deformer",
        "how_title": "How to Use",
        "how_body": (
            "1. Create or select one or more probe transforms (e.g. probeLocator, locator, joint).\n"
            "2. Shift-select the target mesh to deform last, then click a Create button.\n"
            "3. Click 'Move Probes' (or select probes in Object Mode [F8]) and\n"
            "   move (W), rotate (E), or scale (R) them to deform the mesh."
        ),
        "create_basic": "Create probeDeformer",
        "create_arap": "Create probeDeformerARAP",
        "create_loc": "Create Probe Locator",
        "paint": "Paint Weights",
        "vcol": "Toggle Vertex Color",
        "open_sample_btn": "Open Sample Scene",
        "refresh": "Refresh",
        "lang_btn": "日本語",
        "move_probes": "Move Probes",
        "new_probe": "+ New Probe",
        "sel_target": "Target",
        "sel_one": "Sel",
        "select": "Select",
        "add_probe": "Add Selection",
        "reset_pose": "Record Rest",
        "restore_handles": "Handles to Rest",
        "paint_card": "Paint",
        "set_sup": "Set Supervisor Mesh",
        "delete": "Delete",
        "remove": "Remove",
        "sec_basic": "Basic",
        "sec_weights": "Weights",
        "sec_ramps": "Weight Curves (draw mode)",
        "sec_probes": "Connected Probes",
        "sec_arap": "ARAP Regularization",
        "sec_vis": "Visualisation",
        "presets": "Presets:",
        "p_lie": "Lie (SRL)",
        "p_se": "Screw (SSE)",
        "p_linear": "Fast Linear",
        "p_cotan": "Cotan Harmonic",
        "empty": "No probe deformer nodes in the current scene.",
        "sel_none": "Selection: none (select probe(s) -> Shift-select target mesh)",
        "sel_target_only": "Selection: Target = {0} (0 probes selected — select probes first or add later)",
        "sel_ready": "Ready: Probes ({0})  ->  Target = {1}",
        "card_conn": "Probes: {0}  ->  Target: {1}",
        "warn_sel": "Select probe transforms first, then Shift-select the target mesh (or select the target mesh alone).",
        "warn_probe": "Select one or more transforms to add as probes.",
        "warn_no_probes": "No probe transforms are connected to {0}.",
        "warn_no_target": "No target mesh is connected to {0}.",
        "warn_missing": "Plugin '{0}' could not be loaded for Maya {1}. Build it with 'python build.py' or check MAYA_PLUG_IN_PATH.",
        "msg_created": "Created {0}: {1}",
        "msg_reset": "Updated rest probe transforms for {0}",
        "msg_restored": "Restored {0} handle(s) to rest pose (skipped {1} locked/connected).",
        "msg_sel_probes": "Selected {0} probe(s) for '{1}'.",
        "msg_sel_target": "Selected target mesh '{0}'.",
        "msg_new_probe": "Created and attached probe '{0}' to '{1}'.",
        "msg_sample_opened": "Opened sample '{0}'. Scrub timeline to view animation, or use Samples -> Unkey Sample Handles to pose freely.",
        "msg_keys_released": "Cleared animation keys on {0} sample handle(s) at frame {1}.",
        "warn_node_missing": "Node '{0}' no longer exists. Refreshing list.",
        "warn_preset_skipped": "Preset skipped locked or connected attributes: {0}",
        "warn_vis_off": "Visualisation Mode is currently 'off'. Set Visualisation Mode in a deformer card to inspect vertex colors.",
        "menu_create": "Create",
        "menu_samples": "Samples",
        "menu_unkey_sample": "Unkey Sample Handles (Free Pose)",
        "menu_help": "Help",
        "menu_help_guide": "Usage Guide...",
        "help_win_title": "Probe Deformer - Usage Guide",
        "close": "Close",
        "help_detail": (
            "Probe Deformer - Usage Guide\n"
            "============================\n\n"
            "1. Creating a Deformer\n"
            "  - Click 'Create Probe Locator' (or use any Maya locator, joint, or transform).\n"
            "  - Position probes near the regions you want to control.\n"
            "  - Select the probe transforms first, then Shift-select the target mesh last.\n"
            "  - Click 'Create probeDeformer' or 'Create probeDeformerARAP'.\n\n"
            "2. Manipulating Probes\n"
            "  - Click 'Move Probes' on the deformer card to select all connected probes\n"
            "    in Object Mode (F8) with the Move tool active.\n"
            "  - Translate (W), rotate (E), or scale (R) any probe transform to deform.\n"
            "  - To reposition probes without deforming the mesh, move them and click\n"
            "    'Record Rest' to save their current transforms as the new rest pose.\n"
            "  - Click 'Handles to Rest' to move unlocked probes back to their recorded rest pose.\n"
            "  - Use 'Add Selection' to attach additional transforms later.\n\n"
            "3. Deformer Types\n"
            "  - probeDeformer: Direct affine/Lie blending driven by probe transforms.\n"
            "  - probeDeformerARAP: Adds As-Rigid-As-Possible mesh regularization.\n\n"
            "4. Parameters & Tools\n"
            "  - Envelope: Overall blend factor (0 = rest pose, 1 = full deformation).\n"
            "  - Blend Mode: Transformation interpolation (expSO+expSym, expSE+expSym,\n"
            "    logmatrix3/4, quat+linear, linear).\n"
            "  - World Mode: Evaluate probe transforms in world space (ON) or object space (OFF).\n"
            "  - Weight Mode: inverse distance, cut-off radius, draw (curves), gaussian, or harmonic-cotan.\n"
            "  - Weight Smoothness: Softens inverse-distance and harmonic constraint peaks to prevent spikes\n"
            "    (set to 0.0 for legacy unsoftened behavior).\n"
            "  - Weight Curves: Used when Weight Mode is set to 'draw'.\n"
            "  - Connected Probes: Per-probe influence weight (prw) and ARAP constraint radius (prcr).\n"
            "  - Visualisation + Toggle Vertex Color: Display effect (last probe's rotation weight)\n"
            "    or stiffness on both nodes; energy and constraint modes are ARAP only.\n"
            "  - Set Supervisor Mesh (ARAP): Connects selected mesh(es) as target reference\n"
            "    for stiffness learning mode.\n"
            "  - Paint Weights: Paint per-vertex deformer influence."
        ),
        "confirm_sample": "Open sample scene '{0}'?\nUnsaved changes in the current scene will be lost.",
        "warn_no_sample": "Sample scene not found: {0}",
    },
    "ja": {
        "title": "Probe Deformer",
        "how_title": "使い方",
        "how_body": (
            "1. プローブ用のトランスフォーム（probeLocator、ロケーター、ジョイント等）を作成・配置します。\n"
            "2. プローブを選択し、最後に変形対象メッシュを Shift+選択して「作成」を押します。\n"
            "3. 「プローブを選択・移動」を押すか（オブジェクトモード [F8]）、\n"
            "   プローブを移動 (W)・回転 (E)・拡大縮小 (R) すると変形します。"
        ),
        "create_basic": "probeDeformer を作成",
        "create_arap": "probeDeformerARAP を作成",
        "create_loc": "probeLocator を作成",
        "paint": "ウェイトペイント",
        "vcol": "頂点カラー表示切替",
        "open_sample_btn": "サンプルシーンを開く",
        "refresh": "更新",
        "lang_btn": "EN",
        "move_probes": "プローブを選択・移動",
        "new_probe": "+ 新規プローブ追加",
        "sel_target": "対象選択",
        "sel_one": "選択",
        "select": "選択",
        "add_probe": "選択を追加",
        "reset_pose": "初期ポーズ登録",
        "restore_handles": "初期位置へ戻す",
        "paint_card": "ペイント",
        "set_sup": "教師メッシュ設定",
        "delete": "削除",
        "remove": "解除",
        "sec_basic": "基本設定",
        "sec_weights": "ウェイト設定",
        "sec_ramps": "ウェイトカーブ (draw モード)",
        "sec_probes": "接続中のプローブ",
        "sec_arap": "ARAP メッシュ正則化",
        "sec_vis": "可視化",
        "presets": "プリセット:",
        "p_lie": "Lie (SRL)",
        "p_se": "Screw (SSE)",
        "p_linear": "高速線形",
        "p_cotan": "Cotan 調和",
        "empty": "シーン内に ProbeDeformer ノードがありません。",
        "sel_none": "選択中: なし（プローブ → 対象メッシュの順に選択）",
        "sel_target_only": "選択中: 対象 = {0}（プローブ未選択 — 先に選択するか作成後に追加）",
        "sel_ready": "準備完了: プローブ ({0}個)  →  対象 = {1}",
        "card_conn": "プローブ: {0}個  →  対象: {1}",
        "warn_sel": "プローブ → 対象メッシュの順に選択してください（対象メッシュ単体でも作成できます）。",
        "warn_probe": "追加するプローブのトランスフォームを選択してください。",
        "warn_no_probes": "{0} に接続されたプローブがありません。",
        "warn_no_target": "{0} に対象メッシュが接続されていません。",
        "warn_missing": "プラグイン '{0}' を Maya {1} で読み込めませんでした。'python build.py' でビルドするか MAYA_PLUG_IN_PATH を確認してください。",
        "msg_created": "{0} を作成しました: {1}",
        "msg_reset": "{0} の初期プローブ姿勢を更新しました",
        "msg_restored": "ハンドル {0} 個を初期ポーズに戻しました（ロック・接続済みのためスキップ: {1} 個）。",
        "msg_sel_probes": "'{1}' のプローブ {0} 個を選択しました。",
        "msg_sel_target": "対象メッシュ '{0}' を選択しました。",
        "msg_new_probe": "新規プローブ '{0}' を作成し '{1}' に追加しました。",
        "msg_sample_opened": "サンプル '{0}' を開きました。タイムラインでアニメーションを確認できます。自由に編集する場合は「サンプル → サンプルのキー解除」を使用してください。",
        "msg_keys_released": "フレーム {1} でサンプルハンドル {0} 個のキーを解除しました。",
        "warn_node_missing": "ノード '{0}' は存在しません。一覧を更新します。",
        "warn_preset_skipped": "ロックまたは接続済みのためスキップした属性: {0}",
        "warn_vis_off": "Visualisation Mode が現在 'off' です。可視化モードを切り替えてください。",
        "menu_create": "Create",
        "menu_samples": "サンプル",
        "menu_unkey_sample": "サンプルのキー解除（自由変形）",
        "menu_help": "ヘルプ",
        "menu_help_guide": "使い方ガイド...",
        "help_win_title": "Probe Deformer - 使い方ガイド",
        "close": "閉じる",
        "help_detail": (
            "Probe Deformer - 使い方ガイド\n"
            "=============================\n\n"
            "1. デフォーマの作成\n"
            "  - 「probeLocator を作成」ボタン、または通常のロケーター・ジョイント・\n"
            "    トランスフォームを変形したい領域の近くに配置します。\n"
            "  - プローブを先に選択し、最後に変形対象メッシュを Shift+選択します。\n"
            "  - 「probeDeformer を作成」または「probeDeformerARAP を作成」をクリックします。\n\n"
            "2. プローブの操作\n"
            "  - カード内の「プローブを選択・移動」を押すと、接続中の全プローブを\n"
            "    オブジェクトモード (F8) で選択して移動ツールに切り替えます。\n"
            "  - プローブを移動 (W)・回転 (E)・拡大縮小 (R) するとメッシュが変形します。\n"
            "  - 初期位置だけを変更したい場合は移動後に「初期ポーズ登録」を押してください。\n"
            "  - 「初期位置へ戻す」を押すとロック・接続されていないプローブを登録済み位置に戻します。\n"
            "  - 「選択を追加」で後からプローブを追加できます。\n\n"
            "3. デフォーマの種類\n"
            "  - probeDeformer: プローブ変換を直接補間して変形します。\n"
            "  - probeDeformerARAP: As-Rigid-As-Possible 正則化を加えた変形を行います。\n\n"
            "4. 主なパラメータとツール\n"
            "  - Envelope: 全体の適用率（0 = 元形状、1 = 最大変形）。\n"
            "  - Blend Mode: 変換行列の補間方式（expSO+expSym、expSE+expSym、logmatrix3/4、quat+linear、linear）。\n"
            "  - World Mode: ワールド空間 (ON) またはローカル空間 (OFF) で評価します。\n"
            "  - Weight Mode: inverse（逆距離）、cut-off（半径減衰）、draw（カーブ）、gaussian（ガウシアン）、harmonic-cotan。\n"
            "  - Weight Smoothness: 逆距離や調和拘束のピークを平滑化し、尖りを抑えます（0.0 で従来挙動）。\n"
            "  - ウェイトカーブ: Weight Mode が 'draw' のときに参照される減衰カーブです。\n"
            "  - 接続中のプローブ: 個別の重み (prw) と ARAP 拘束半径 (prcr) を調整できます。\n"
            "  - 可視化 + 頂点カラー表示切替: effect（末尾プローブの回転ウェイト）と stiffness は両ノード対応、\n"
            "    energy と constraint は probeDeformerARAP 専用です。\n"
            "  - 教師メッシュ設定 (ARAP): stiffnessMode の learn 用に参照メッシュを接続します。\n"
            "  - ウェイトペイント: 頂点ごとの影響度を塗ることができます。"
        ),
        "confirm_sample": "サンプルシーン '{0}' を開きますか？\n現在のシーンの未保存の変更は失われます。",
        "warn_no_sample": "サンプルシーンが見つかりません: {0}",
    },
}

_ANN = {
    "en": {
        "refresh": "Reload the list of probe deformer nodes in the current scene.",
        "lang_btn": "Switch UI language between English and Japanese.",
        "help_btn": "Open the detailed usage and parameter guide.",
        "create_basic": "Create a probeDeformer node (select probes first, then Shift-select target mesh).",
        "create_arap": "Create a probeDeformerARAP node with ARAP regularization (select probes first, then target).",
        "create_loc": "Create a probeLocator at the center of the current selection (or origin).",
        "open_sample_btn": "Open the bundled sample scene to try this deformer.",
        "paint": "Open the Paint Attributes tool for the deformer's per-vertex weights.",
        "vcol": "Toggle mesh vertex color display to inspect visualisation output.",
        "move_probes": "Select all connected probe transforms in Object Mode (F8) with the Move tool active.",
        "new_probe": "Create a new probeLocator at the selection center (or target center) and attach it.",
        "sel_target": "Select the deformed target mesh in Object Mode (F8).",
        "sel_one": "Select this specific probe transform with the Move tool active.",
        "select": "Select this deformer node in Maya.",
        "add_probe": "Add currently selected transform(s) as probes to this deformer.",
        "reset_pose": "Store the current world transforms of all connected probes as the new rest pose.",
        "restore_handles": "Move unlocked/unconnected probes back to their stored rest pose (ipm).",
        "paint_card": "Open the Paint Attributes tool specifically for this deformer node.",
        "set_sup": "Connect selected mesh(es) as supervised reference meshes for ARAP stiffness learning.",
        "delete": "Delete this deformer node from the scene.",
        "remove": "Disconnect and remove this probe from the deformer.",
        "p_lie": "Preset: expSO+expSym (Lie SRL) blending.",
        "p_se": "Preset: expSE+expSym (Screw SSE) blending.",
        "p_linear": "Preset: fast linear matrix blending.",
        "p_cotan": "Preset: switch weightMode to harmonic-cotan weights.",
        "envelope": "Global blend weight of the deformer (0 = rest pose, 1 = full deformation).",
        "blendMode": "Matrix interpolation method (expSO+expSym, expSE+expSym, logmatrix3/4, quat+linear, linear).",
        "worldMode": "ON: evaluate probe transforms in world space. OFF: local object space.",
        "rotationConsistency": "Keep rotation interpolation consistent across probes to avoid sudden flips.",
        "frechetSum": "Use iterative Frechet averaging when blending rotations.",
        "weightMode": "Weight falloff: inverse distance, cut-off radius, draw (curves), gaussian, or harmonic-cotan.",
        "effectRadius": "Maximum influence radius used in cut-off, draw, and gaussian weight modes.",
        "normExponent": "Exponent controlling how sharply weights decay with distance.",
        "weightSmoothness": "Softening factor relative to handle spacing/mesh scale (0 = legacy unsoftened weights).",
        "normaliseWeight": "Normalisation method for probe weights (NONE, Linear, or Softmax).",
        "areaWeighted": "Weight vertices proportionally to surrounding face area.",
        "neighbourWeighting": "Smooth/couple weights across neighbouring mesh vertices.",
        "wcr": "Rotation weight falloff curve vs distance (used when Weight Mode is 'draw').",
        "wcs": "Shear/scale weight falloff curve vs distance (used when Weight Mode is 'draw').",
        "wcl": "Translation weight falloff curve vs distance (used when Weight Mode is 'draw').",
        "probe_weight": "Relative influence weight for this probe.",
        "probe_cr": "ARAP constraint radius around this probe.",
        "iteration": "Number of local-global ARAP solver iterations per evaluation.",
        "tetMode": "Tetrahedral element type used for ARAP regularization.",
        "constraintMode": "How target vertices are constrained during ARAP solve (neighbour or closestFace).",
        "constraintWeight": "Stiffness of positional constraints relative to ARAP rigidity.",
        "constraintRadius": "Influence radius for ARAP positional constraints.",
        "translationWeight": "Balance between translation and rotation preservation in ARAP.",
        "stiffnessMode": "ARAP stiffness source: off, painted weight, or learn from supervised mesh.",
        "visualisationMode": "Choose data to write to vertex colors (effect shows the last probe's rotation weight; energy/constraint are ARAP only).",
        "visualisationMultiplier": "Scale multiplier for vertex color visualisation intensity.",
    },
    "ja": {
        "refresh": "シーン内の ProbeDeformer ノード一覧を更新します。",
        "lang_btn": "UI 表示言語を英語 / 日本語で切り替えます。",
        "help_btn": "詳しい使い方とパラメータ解説ウィンドウを開きます。",
        "create_basic": "probeDeformer ノードを作成します（プローブ → 対象メッシュの順に選択）。",
        "create_arap": "ARAP 正則化付きの probeDeformerARAP を作成します（プローブ → 対象の順に選択）。",
        "create_loc": "現在の選択範囲の中心（未選択時は原点）に probeLocator を作成します。",
        "open_sample_btn": "同梱のサンプルシーンを開きます。",
        "paint": "対象メッシュのデフォーマウェイトをペイントするツールを開きます。",
        "vcol": "可視化結果を確認するためのメッシュ頂点カラー表示を切り替えます。",
        "move_probes": "接続中の全プローブをオブジェクトモード (F8) で選択し、移動ツールに切り替えます。",
        "new_probe": "選択位置（未選択時は対象メッシュ中心）に新規 probeLocator を作成して追加します。",
        "sel_target": "変形対象メッシュをオブジェクトモード (F8) で選択します。",
        "sel_one": "このプローブ単体を選択して移動ツールに切り替えます。",
        "select": "このデフォーマノードを選択します。",
        "add_probe": "現在選択中のトランスフォームをプローブとして追加します。",
        "reset_pose": "接続中プローブの現在位置・姿勢を新しい初期ポーズ (rest pose) として登録します。",
        "restore_handles": "ロック・接続されていないプローブを保存済みの初期ポーズ (ipm) へ戻します。",
        "paint_card": "このデフォーマノードのウェイトペイントツールを開きます。",
        "set_sup": "選択中のメッシュを ARAP 剛性学習用の教師メッシュとして接続します。",
        "delete": "このデフォーマノードをシーンから削除します。",
        "remove": "このプローブをデフォーマから解除します。",
        "p_lie": "プリセット: expSO+expSym (Lie SRL) 補間。",
        "p_se": "プリセット: expSE+expSym (Screw SSE) 補間。",
        "p_linear": "プリセット: 高速な線形補間。",
        "p_cotan": "プリセット: ウェイトモードを harmonic-cotan に設定します。",
        "envelope": "デフォーマ全体の適用率（0 = 変形なし、1 = 最大変形）。",
        "blendMode": "変換行列の補間方式（expSO+expSym、expSE+expSym、logmatrix3/4、quat+linear、linear）。",
        "worldMode": "ON: プローブをワールド空間で評価。OFF: ローカル空間で評価。",
        "rotationConsistency": "プローブ間の回転補間の整合性を保ち、急な反転を抑えます。",
        "frechetSum": "回転の合成に反復フレシェ平均を使用します。",
        "weightMode": "ウェイト方式: inverse（逆距離）、cut-off（半径減衰）、draw（カーブ）、gaussian、harmonic-cotan。",
        "effectRadius": "cut-off / draw / gaussian モードでの影響半径。",
        "normExponent": "距離に対するウェイト減衰の鋭さを決める指数。",
        "weightSmoothness": "プローブ間隔・メッシュサイズに対する平滑化係数（0 で従来の尖った逆距離挙動）。",
        "normaliseWeight": "プローブウェイトの正規化方式（NONE / Linear / Softmax）。",
        "areaWeighted": "周囲の面の面積に比例して重み付けします。",
        "neighbourWeighting": "隣接頂点を用いてウェイトを平滑化します。",
        "wcr": "回転成分の距離減衰カーブ（Weight Mode が 'draw' のときに有効）。",
        "wcs": "せん断・スケール成分の距離減衰カーブ（Weight Mode が 'draw' のときに有効）。",
        "wcl": "並進成分の距離減衰カーブ（Weight Mode が 'draw' のときに有効）。",
        "probe_weight": "このプローブの相対的な影響ウェイト。",
        "probe_cr": "このプローブ周囲の ARAP 拘束半径。",
        "iteration": "ARAP ソルバーの反復回数。",
        "tetMode": "ARAP 正則化に使用する四面体要素の種類。",
        "constraintMode": "ARAP 計算時の拘束方式（neighbour / closestFace）。",
        "constraintWeight": "ARAP 剛性に対する位置拘束の重み。",
        "constraintRadius": "ARAP 位置拘束の影響半径。",
        "translationWeight": "ARAP における並進と回転のバランス。",
        "stiffnessMode": "ARAP 剛性の指定方式（off / painted weight / learn）。",
        "visualisationMode": "頂点カラーに書き出すデータを選択します（effect は末尾プローブの回転ウェイト、energy/constraint は ARAP 専用）。",
        "visualisationMultiplier": "頂点カラー可視化の明るさ倍率。",
    },
}

_LBL = {
    "en": {
        "envelope": "Envelope",
        "blendMode": "Blend Mode",
        "worldMode": "World Mode",
        "rotationConsistency": "Rotation Consistency",
        "frechetSum": "Frechet Sum",
        "weightMode": "Weight Mode",
        "effectRadius": "Effect Radius",
        "normExponent": "Norm Exponent",
        "weightSmoothness": "Weight Smoothness",
        "normaliseWeight": "Normalise Weight",
        "areaWeighted": "Area Weight",
        "neighbourWeighting": "Neighbour Weighting",
        "wcr": "Rotation Curve",
        "wcs": "Shear Curve",
        "wcl": "Translation Curve",
        "iteration": "Iteration",
        "tetMode": "Tet Mode",
        "constraintMode": "Constraint Mode",
        "constraintWeight": "Constraint Weight",
        "constraintRadius": "Constraint Radius",
        "translationWeight": "Translation Weight",
        "stiffnessMode": "Stiffness Mode",
        "visualisationMode": "Visualisation",
        "visualisationMultiplier": "Multiplier",
    },
    "ja": {
        "envelope": "エンベロープ",
        "blendMode": "補間方式",
        "worldMode": "ワールド空間",
        "rotationConsistency": "回転整合性",
        "frechetSum": "フレシェ平均",
        "weightMode": "ウェイト方式",
        "effectRadius": "影響半径",
        "normExponent": "減衰指数",
        "weightSmoothness": "平滑化",
        "normaliseWeight": "ウェイト正規化",
        "areaWeighted": "面積重み",
        "neighbourWeighting": "隣接平滑化",
        "wcr": "回転カーブ",
        "wcs": "せん断カーブ",
        "wcl": "並進カーブ",
        "iteration": "反復回数",
        "tetMode": "四面体要素",
        "constraintMode": "拘束方式",
        "constraintWeight": "拘束の重み",
        "constraintRadius": "拘束半径",
        "translationWeight": "並進の重み",
        "stiffnessMode": "剛性モード",
        "visualisationMode": "可視化モード",
        "visualisationMultiplier": "表示倍率",
    },
}


def _script_dir():
    try:
        return os.path.dirname(os.path.abspath(__file__))
    except Exception:
        return ""


def _maya_version():
    try:
        return str(cmds.about(version=True)).split()[0]
    except Exception:
        return ""


def _add_local_plugin_paths():
    base = _script_dir()
    if not base:
        return []
    root = os.path.dirname(base) if os.path.basename(base).lower() == str("scripts") else base
    ver = _maya_version()
    candidates = [os.path.join(root, str("plug-ins"), str(ver))] if ver else []
    candidates += [os.path.join(root, str("plug-ins")), root]
    existing = [p for p in candidates if os.path.isdir(p)]
    env_key = str("MAYA_PLUG_IN_PATH")
    parts = [p for p in os.environ.get(env_key, str("")).split(os.pathsep) if p]
    changed = False
    for p in existing:
        if p not in parts:
            parts.insert(0, p)
            changed = True
    if changed:
        os.environ[env_key] = os.pathsep.join(parts)
    return existing


def _get_lang():
    if cmds.optionVar(exists=OPT_LANG):
        val = cmds.optionVar(query=OPT_LANG)
        if val in _TEXT:
            return val
    try:
        ui_lang = cmds.about(uiLanguage=True)
        if ui_lang and str(ui_lang).lower().startswith("ja"):
            return "ja"
    except Exception:
        pass
    return "en"


def _ensure_plugin_loaded(plugin_name, quiet=False):
    for c in (plugin_name, plugin_name + ".py"):
        try:
            if cmds.pluginInfo(c, query=True, loaded=True):
                return True
        except Exception:
            pass
    paths = _add_local_plugin_paths()
    try:
        cmds.loadPlugin(plugin_name, quiet=True)
        return True
    except Exception:
        pass
    for d in paths:
        for ext in (".mll", ".bundle", ".so", ".py"):
            fp = os.path.join(d, str(plugin_name + ext))
            if os.path.isfile(fp):
                try:
                    cmds.loadPlugin(fp, quiet=True)
                    return True
                except Exception:
                    pass
    if not quiet:
        cmds.warning(_TEXT[_get_lang()]["warn_missing"].format(plugin_name, _maya_version()))
    return False


def _notify(msg):
    try:
        if not cmds.about(batch=True):
            cmds.inViewMessage(amg=msg, pos="topCenter", fade=True, fadeStayTime=1800)
    except Exception:
        pass
    print(msg)


def _get_mesh_shape(node):
    if not node or not cmds.objExists(node):
        return None
    if cmds.nodeType(node) == "mesh":
        return node
    shapes = cmds.listRelatives(node, shapes=True, noIntermediate=True, type="mesh", fullPath=True) or []
    return shapes[0] if shapes else None


def _safe_attr_ctrl(node, attr, label, ann=""):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        if ann:
            cmds.attrControlGrp(label=label, attribute=plug, annotation=ann)
        else:
            cmds.attrControlGrp(label=label, attribute=plug)


def _bbox_diag(node, default=20.0):
    if not node or not cmds.objExists(node):
        return default
    try:
        b = cmds.exactWorldBoundingBox(node)
        d = sum((b[i + 3] - b[i]) ** 2 for i in range(3)) ** 0.5
        return max(1e-3, d)
    except Exception:
        return default


def _set_if_free(plug, value):
    if not cmds.objExists(plug):
        return False
    try:
        if not cmds.getAttr(plug, settable=True):
            return False
        cmds.setAttr(plug, value)
        return True
    except Exception:
        return False


def _safe_slider(node, attr, label, mn, mx, ann="", field_min=None, field_max=None):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        cur = None
        try:
            cur = float(cmds.getAttr(plug))
        except Exception:
            cur = None
        top = max(mx, cur * 1.5) if (cur is not None and cur > mx) else mx
        kw = {
            "label": label,
            "attribute": plug,
            "minValue": mn,
            "maxValue": top,
            "columnWidth3": (165, 65, 155),
        }
        if field_min is not None:
            kw["fieldMinValue"] = field_min
        if field_max is not None:
            kw["fieldMaxValue"] = field_max
        if ann:
            kw["annotation"] = ann
        cmds.attrFieldSliderGrp(**kw)


def _toggle_vertex_colors(warn_cb=None):
    sel = cmds.ls(selection=True, long=True, objectsOnly=True) or []
    shapes = []
    for s in sel:
        sh = _get_mesh_shape(s)
        if sh and sh not in shapes:
            shapes.append(sh)
    # Fall back to deformer geometries if nothing (or only locators) is selected
    vis_all_off = True
    deformer_nodes = []
    for dt in DEFORMER_TYPES:
        if cmds.pluginInfo(dt, query=True, loaded=True):
            for n in cmds.ls(type=dt) or []:
                deformer_nodes.append(n)
                try:
                    if cmds.objExists(n + ".visualisationMode") and int(cmds.getAttr(n + ".visualisationMode")) != 0:
                        vis_all_off = False
                except Exception:
                    pass
    if not shapes:
        for n in deformer_nodes:
            for g in cmds.deformer(n, query=True, geometry=True) or []:
                sh = _get_mesh_shape(g)
                if sh and sh not in shapes:
                    shapes.append(sh)
    if not shapes:
        return 0
    cmds.undoInfo(openChunk=True)
    try:
        for shape in shapes:
            cur = cmds.getAttr(shape + ".displayColors")
            cmds.setAttr(shape + ".displayColors", not cur)
            if not cur:
                try:
                    cmds.polyOptions(shape, colorShadedDisplay=True, colorMaterialChannel="emission")
                except Exception:
                    pass
    finally:
        cmds.undoInfo(closeChunk=True)
    if vis_all_off and deformer_nodes and warn_cb:
        warn_cb()
    return len(shapes)


class UI_ProbeDeformer(object):
    uiID = "ProbeDeformer"
    title = "ProbeDeformerPlugin"

    def __init__(self):
        self.lang = _get_lang()
        self._childLayout = None
        self._how_collapsed = False
        self._sel_status_ctrl = None
        self._refresh_pending = False
        self._lang_pending = False
        self._collapsed_cards = {}
        self._cards = {}
        for dtype in DEFORMER_TYPES + ["probeLocator"]:
            _ensure_plugin_loaded(dtype, quiet=True)
        if not cmds.about(batch=True):
            self._build_window()

    def _require_node(self, node):
        if not node or not cmds.objExists(node):
            cmds.warning(self._tr("warn_node_missing").format(node))
            self.updateUI()
            return False
        return True

    def _resolve_create_selection(self):
        transforms = cmds.ls(selection=True, type="transform", long=True) or []
        if not transforms:
            return [], None, "none"
        target = None
        for idx in range(len(transforms) - 1, -1, -1):
            if _get_mesh_shape(transforms[idx]):
                target = transforms[idx]
                probes = [t for i, t in enumerate(transforms) if i != idx]
                if not probes:
                    return [], target, "target_only"
                return probes, target, "ready"
        return [], transforms[-1], "no_mesh"

    def _tr(self, key):
        return _TEXT[self.lang][key]

    def _ann(self, key):
        return _ANN[self.lang][key]

    def _lbl(self, key):
        return _LBL[self.lang][key]

    def getHelpText(self):
        return self._tr("help_detail")

    def showHelp(self):
        text = self.getHelpText()
        if cmds.about(batch=True):
            return text
        help_id = self.uiID + "HelpWin"
        if cmds.window(help_id, exists=True):
            cmds.deleteUI(help_id)
        win = cmds.window(help_id, title=self._tr("help_win_title"), widthHeight=(560, 520), sizeable=True)
        form = cmds.formLayout(numberOfDivisions=100)
        sf = cmds.scrollField(editable=False, wordWrap=True, text=text)
        btn = cmds.button(
            label=self._tr("close"),
            height=26,
            command=lambda _x, wid=help_id: cmds.deleteUI(wid) if cmds.window(wid, exists=True) else None,
        )
        cmds.formLayout(
            form,
            edit=True,
            attachForm=[
                (sf, "top", 6), (sf, "left", 6), (sf, "right", 6),
                (btn, "left", 6), (btn, "right", 6), (btn, "bottom", 6),
            ],
            attachControl=[(sf, "bottom", 6, btn)],
        )
        cmds.showWindow(win)
        return text

    def _build_window(self):
        if cmds.window(self.uiID, exists=True):
            cmds.deleteUI(self.uiID)
        win = cmds.window(
            self.uiID,
            title=self._tr("title"),
            menuBar=True,
            widthHeight=(500, 680),
            sizeable=True,
        )
        cmds.menu(label=self._tr("menu_create"), tearOff=True)
        for dtype in DEFORMER_TYPES + ["probeLocator"]:
            ann_key = "create_basic" if dtype == "probeDeformer" else ("create_arap" if dtype == "probeDeformerARAP" else "create_loc")
            cmds.menuItem(label=dtype, annotation=self._ann(ann_key), command=lambda _x, dt=dtype: self.initPlugin(dt))
        self._build_samples_menu()
        cmds.menu(label=self._tr("menu_help"), helpMenu=True, tearOff=True)
        cmds.menuItem(label=self._tr("menu_help_guide"), annotation=self._ann("help_btn"), command=lambda _x: self.showHelp())

        self._root = cmds.formLayout(numberOfDivisions=100)
        self._header = cmds.columnLayout(adjustableColumn=True, rowSpacing=4)

        cmds.rowLayout(numberOfColumns=4, adjustableColumn=1, columnAttach=[(1, "both", 2), (2, "both", 2), (3, "both", 2), (4, "both", 2)])
        cmds.text(label="<b>Probe Deformer</b>  (Maya 2014–2027)", align="left")
        cmds.button(label=self._tr("refresh"), width=72, annotation=self._ann("refresh"), command=lambda _x: self.updateUI())
        cmds.button(label=self._tr("lang_btn"), width=64, annotation=self._ann("lang_btn"), command=lambda _x: self._toggle_lang())
        cmds.button(label="?", width=28, annotation=self._ann("help_btn"), command=lambda _x: self.showHelp())
        cmds.setParent("..")

        cmds.frameLayout(
            label=self._tr("how_title"),
            collapsable=True,
            collapse=self._how_collapsed,
            collapseCommand=lambda: setattr(self, "_how_collapsed", True),
            expandCommand=lambda: setattr(self, "_how_collapsed", False),
            marginWidth=6,
            marginHeight=4,
        )
        cmds.text(label=self._tr("how_body"), align="left")
        cmds.setParent("..")

        self._sel_status_ctrl = cmds.text(label="", align="left")
        self.updateSelectionStatus()

        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(235, 235))
        cmds.button(
            label=self._tr("create_basic"),
            height=28,
            backgroundColor=(0.24, 0.42, 0.56),
            annotation=self._ann("create_basic"),
            command=lambda _x: self.initPlugin("probeDeformer"),
        )
        cmds.button(
            label=self._tr("create_arap"),
            height=28,
            backgroundColor=(0.28, 0.48, 0.40),
            annotation=self._ann("create_arap"),
            command=lambda _x: self.initPlugin("probeDeformerARAP"),
        )
        cmds.setParent("..")

        cmds.rowLayout(numberOfColumns=3, columnWidth3=(155, 155, 155))
        cmds.button(label=self._tr("create_loc"), annotation=self._ann("create_loc"), command=lambda _x: self.initPlugin("probeLocator"))
        cmds.button(label=self._tr("paint"), annotation=self._ann("paint"), command=lambda _x: self._paint_weights())
        cmds.button(label=self._tr("vcol"), annotation=self._ann("vcol"), command=lambda _x: _toggle_vertex_colors(lambda: cmds.warning(self._tr("warn_vis_off"))))
        cmds.setParent("..")

        cmds.separator(style="in", height=8)
        cmds.setParent(self._root)

        self._scroll = cmds.scrollLayout(childResizable=True, horizontalScrollBarThickness=0)
        self._parentLayout = cmds.columnLayout(adjustableColumn=True, rowSpacing=6)
        self.createUISet()

        cmds.formLayout(
            self._root,
            edit=True,
            attachForm=[
                (self._header, "top", 6), (self._header, "left", 6), (self._header, "right", 6),
                (self._scroll, "left", 4), (self._scroll, "right", 4), (self._scroll, "bottom", 6),
            ],
            attachControl=[(self._scroll, "top", 4, self._header)],
        )
        if not cmds.about(batch=True):
            for ev, cb in (
                ("SelectionChanged", lambda: self._on_selection_changed()),
                ("SceneOpened", lambda: self._on_scene_changed()),
                ("NewSceneOpened", lambda: self._on_scene_changed()),
                ("Undo", lambda: self.updateUI()),
                ("Redo", lambda: self.updateUI()),
                ("NameChanged", lambda: self.updateUI()),
            ):
                try:
                    cmds.scriptJob(event=[ev, cb], parent=win, protected=True)
                except Exception:
                    pass
        cmds.showWindow(win)

    def _on_selection_changed(self):
        self.updateSelectionStatus()
        self._sync_cards()

    def _sync_cards(self):
        if cmds.about(batch=True) or not self._cards:
            return
        types = set(DEFORMER_TYPES)
        active = set()
        for s in cmds.ls(selection=True, long=True, objectsOnly=True) or []:
            try:
                near = (cmds.listHistory(s, pruneDagObjects=True) or []) + (cmds.listHistory(s, future=True, pruneDagObjects=True) or [])
            except Exception:
                near = []
            for h in near:
                if cmds.objExists(h) and cmds.nodeType(h) in types:
                    active.add(h)
        if active:
            for node, frame in self._cards.items():
                if cmds.frameLayout(frame, exists=True):
                    col = node not in active
                    cmds.frameLayout(frame, edit=True, collapse=col)
                    self._collapsed_cards[node] = col

    def _on_scene_changed(self):
        self.updateSelectionStatus()
        self.updateUI()

    def updateSelectionStatus(self):
        probes, target, state = self._resolve_create_selection()
        if state == "none":
            msg = self._tr("sel_none")
        elif state in ("target_only", "no_mesh"):
            msg = self._tr("sel_target_only").format(target.rsplit("|", 1)[-1]) if target else self._tr("sel_none")
        else:
            msg = self._tr("sel_ready").format(len(probes), target.rsplit("|", 1)[-1])
        if not cmds.about(batch=True) and self._sel_status_ctrl:
            try:
                if cmds.text(self._sel_status_ctrl, exists=True):
                    cmds.text(self._sel_status_ctrl, edit=True, label=msg)
            except Exception:
                pass
        return msg

    def _has_samples(self):
        ex_dir = self._examples_dir()
        if not ex_dir or not os.path.isdir(ex_dir):
            return False
        return any(f.lower().endswith(".ma") for f in os.listdir(ex_dir))

    def _toggle_lang(self):
        self.lang = "ja" if self.lang == "en" else "en"
        cmds.optionVar(stringValue=(OPT_LANG, self.lang))
        if cmds.about(batch=True) or getattr(self, "_lang_pending", False):
            return
        self._lang_pending = True
        cmds.evalDeferred(self._rebuild_lang_now, lowestPriority=True)

    def _rebuild_lang_now(self):
        self._lang_pending = False
        self._build_window()
        if cmds.window(self.uiID + "HelpWin", exists=True):
            self.showHelp()

    def _examples_dir(self):
        try:
            return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), str("examples"))
        except Exception:
            return ""

    def _build_samples_menu(self):
        ex_dir = self._examples_dir()
        if not ex_dir or not os.path.isdir(ex_dir):
            return
        files = sorted(f for f in os.listdir(ex_dir) if f.lower().endswith(".ma"))
        if not files:
            return
        cmds.menu(label=self._tr("menu_samples"), tearOff=True)
        for fname in files:
            cmds.menuItem(label=fname, command=lambda _x, fn=fname: self.loadSampleScene(fn))
        cmds.menuItem(divider=True)
        cmds.menuItem(label=self._tr("menu_unkey_sample"), command=lambda _x: self.releaseSampleKeys())

    def releaseSampleKeys(self):
        handles = []
        seen = set()
        for dt in DEFORMER_TYPES:
            for n in (cmds.ls(type=dt) or []):
                for idx in cmds.getAttr(n + ".pm", multiIndices=True) or []:
                    for c in cmds.listConnections("{0}.pm[{1}]".format(n, idx), source=True, destination=False) or []:
                        lc = (cmds.ls(c, long=True) or [c])[0]
                        if lc not in seen:
                            seen.add(lc)
                            handles.append(lc)
        if not handles:
            return 0
        t0 = cmds.playbackOptions(query=True, minTime=True)
        cmds.undoInfo(openChunk=True)
        try:
            cmds.currentTime(t0)
            cmds.cutKey(handles, clear=True)
            cmds.select(handles[0], replace=True)
        finally:
            cmds.undoInfo(closeChunk=True)
        _notify(self._tr("msg_keys_released").format(len(handles), t0))
        return len(handles)

    def loadSampleScene(self, filename=None, force=False):
        ex_dir = self._examples_dir()
        if not ex_dir or not os.path.isdir(ex_dir):
            cmds.warning(self._tr("warn_no_sample").format(filename or "examples/"))
            return None
        if filename is None:
            files = sorted(f for f in os.listdir(ex_dir) if f.lower().endswith(".ma"))
            if not files:
                cmds.warning(self._tr("warn_no_sample").format("*.ma"))
                return None
            filename = files[0]
        sample_path = os.path.join(ex_dir, str(filename))
        if not os.path.isfile(sample_path):
            cmds.warning(self._tr("warn_no_sample").format(sample_path))
            return None
        for dtype in DEFORMER_TYPES + ["probeLocator"]:
            _ensure_plugin_loaded(dtype, quiet=True)
        if not force and not cmds.about(batch=True) and cmds.file(query=True, modified=True):
            res = cmds.confirmDialog(
                title=self._tr("title"),
                message=self._tr("confirm_sample").format(filename),
                button=["OK", "Cancel"],
                defaultButton="OK",
                cancelButton="Cancel",
                dismissString="Cancel",
            )
            if res != "OK":
                return None
        cmds.file(sample_path, open=True, force=True)
        if not cmds.about(batch=True):
            for dt in DEFORMER_TYPES:
                ns = cmds.ls(type=dt) or []
                if ns:
                    self.selectProbes(ns[0])
                    break
            _notify(self._tr("msg_sample_opened").format(filename))
        if cmds.window(self.uiID, exists=True):
            self.updateUI()
        return sample_path

    def _paint_weights(self, target_node=None):
        deformer_types = list(DEFORMER_TYPES)
        loaded_types = []
        for dt in deformer_types:
            try:
                if cmds.pluginInfo(dt, query=True, loaded=True):
                    loaded_types.append(dt)
                    cmds.makePaintable(dt, "weights", attrType="multiFloat", shapeMode="deformer")
            except Exception:
                pass
        chosen_dtype, chosen_node = None, None
        if target_node and cmds.objExists(target_node) and cmds.nodeType(target_node) in deformer_types:
            geoms = cmds.deformer(target_node, query=True, geometry=True) or []
            if geoms:
                parents = cmds.listRelatives(geoms[0], parent=True, fullPath=True) or []
                cmds.select(parents[0] if parents else geoms[0], replace=True)
            chosen_dtype, chosen_node = cmds.nodeType(target_node), target_node
        if not chosen_node:
            sel = cmds.ls(selection=True, long=True, objectsOnly=True) or []
            for s in sel:
                try:
                    hist = cmds.listHistory(s, pruneDagObjects=True) or []
                except Exception:
                    hist = []
                for h in hist:
                    nt = cmds.nodeType(h)
                    if nt in deformer_types:
                        chosen_dtype, chosen_node = nt, h
                        break
                if chosen_node:
                    break
        if not chosen_node:
            candidates = []
            for dt in loaded_types:
                for n in (cmds.ls(type=dt) or []):
                    candidates.append((dt, n))
            for dt, n in candidates:
                geoms = cmds.deformer(n, query=True, geometry=True) or []
                if geoms:
                    parents = cmds.listRelatives(geoms[0], parent=True, fullPath=True) or []
                    sel_target = parents[0] if parents else geoms[0]
                    cmds.select(sel_target, replace=True)
                    chosen_dtype, chosen_node = dt, n
                    break
        if cmds.about(batch=True):
            return chosen_node
        try:
            if mel.eval('exists "ArtPaintAttrToolOptions"'):
                mel.eval("ArtPaintAttrToolOptions;")
            else:
                mel.eval('artAttrToolScript 3 "";')
            if chosen_dtype and chosen_node:
                try:
                    mel.eval(
                        'if (!`exists "artSetToolAndSelectAttr"`) source "artAttrCreateMenuItems.mel"; '
                        'artSetToolAndSelectAttr("artAttrCtx", "{0}.{1}.weights");'.format(chosen_dtype, chosen_node)
                    )
                except Exception:
                    pass
        except Exception as exc:
            cmds.warning(str(exc))
        return chosen_node

    def createUISet(self):
        cmds.setParent(self._parentLayout)
        self._cards = {}
        self._childLayout = cmds.columnLayout(adjustableColumn=True, rowSpacing=6)
        found = 0
        for dtype in DEFORMER_TYPES:
            if not cmds.pluginInfo(dtype, query=True, loaded=True):
                continue
            for node in cmds.ls(type=dtype) or []:
                found += 1
                self._build_node_card(node, dtype)
        if found == 0:
            cmds.text(label=self._tr("empty"), align="center", height=40)
            if self._has_samples():
                cmds.button(label=self._tr("open_sample_btn"), height=26, annotation=self._ann("open_sample_btn"), command=lambda _x: self.loadSampleScene())

    def _get_target_transform(self, node):
        if not node or not cmds.objExists(node):
            return None
        geoms = cmds.deformer(node, query=True, geometry=True) or []
        if not geoms:
            return None
        if cmds.nodeType(geoms[0]) == "transform":
            return (cmds.ls(geoms[0], long=True) or [geoms[0]])[0]
        parents = cmds.listRelatives(geoms[0], parent=True, fullPath=True) or []
        return parents[0] if parents else geoms[0]

    def _build_node_card(self, node, dtype):
        cmds.setParent(self._childLayout)
        is_col = self._collapsed_cards.get(node, False)
        card = cmds.frameLayout(
            label="{0}  [{1}]".format(node, dtype),
            collapsable=True,
            collapse=is_col,
            collapseCommand=lambda n=node: self._collapsed_cards.__setitem__(n, True),
            expandCommand=lambda n=node: self._collapsed_cards.__setitem__(n, False),
            marginWidth=6,
            marginHeight=6,
        )
        self._cards[node] = card
        cmds.columnLayout(adjustableColumn=True, rowSpacing=4)

        indices = cmds.getAttr(node + ".pm", multiIndices=True) or []
        tgt_tr = self._get_target_transform(node)
        tgt_diag = _bbox_diag(tgt_tr, default=20.0)
        tgt_lbl = tgt_tr.rsplit("|", 1)[-1] if tgt_tr else "-"
        cmds.text(label=self._tr("card_conn").format(len(indices), tgt_lbl), align="left")

        # Move probes & create new probe helper buttons
        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(265, 160))
        cmds.button(
            label=self._tr("move_probes"),
            height=26,
            backgroundColor=(0.22, 0.48, 0.42),
            annotation=self._ann("move_probes"),
            command=lambda _x, n=node: self.selectProbes(n),
        )
        cmds.button(
            label=self._tr("new_probe"),
            height=26,
            annotation=self._ann("new_probe"),
            command=lambda _x, n=node, dt=dtype: self.createAndAddProbe(n, dt),
        )
        cmds.setParent("..")

        # Header buttons
        cmds.rowLayout(numberOfColumns=6, columnWidth6=(56, 48, 80, 90, 90, 52))
        cmds.button(label=self._tr("sel_target"), annotation=self._ann("sel_target"), command=lambda _x, n=node: self.selectTargetMesh(n))
        cmds.button(label=self._tr("select"), annotation=self._ann("select"), command=lambda _x, n=node: cmds.select(n, replace=True) if self._require_node(n) else None)
        cmds.button(label=self._tr("add_probe"), annotation=self._ann("add_probe"), command=lambda _x, n=node, dt=dtype: self.addSelectedProbe(n, dt))
        cmds.button(label=self._tr("reset_pose"), annotation=self._ann("reset_pose"), command=lambda _x, n=node: self.resetProbeRestPose(n))
        cmds.button(label=self._tr("restore_handles"), annotation=self._ann("restore_handles"), command=lambda _x, n=node: self.restoreHandles(n))
        cmds.button(label=self._tr("delete"), backgroundColor=(0.52, 0.24, 0.24), annotation=self._ann("delete"), command=lambda _x, n=node: self.deleteNode(n))
        cmds.setParent("..")

        cmds.button(label=self._tr("paint_card"), height=22, annotation=self._ann("paint_card"), command=lambda _x, n=node: self._paint_weights(target_node=n) if self._require_node(n) else None)

        # Presets
        cmds.rowLayout(numberOfColumns=5, columnWidth5=(74, 82, 92, 82, 92))
        cmds.text(label=self._tr("presets"), align="left")
        cmds.button(label=self._tr("p_lie"), annotation=self._ann("p_lie"), command=lambda _x, n=node: self._apply_preset(n, "lie"))
        cmds.button(label=self._tr("p_se"), annotation=self._ann("p_se"), command=lambda _x, n=node: self._apply_preset(n, "sse"))
        cmds.button(label=self._tr("p_linear"), annotation=self._ann("p_linear"), command=lambda _x, n=node: self._apply_preset(n, "linear"))
        cmds.button(label=self._tr("p_cotan"), annotation=self._ann("p_cotan"), command=lambda _x, n=node: self._apply_preset(n, "cotan"))
        cmds.setParent("..")

        # Basic
        cmds.frameLayout(label=self._tr("sec_basic"), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "envelope", self._lbl("envelope"), self._ann("envelope"))
        _safe_attr_ctrl(node, "blendMode", self._lbl("blendMode"), self._ann("blendMode"))
        _safe_attr_ctrl(node, "worldMode", self._lbl("worldMode"), self._ann("worldMode"))
        _safe_attr_ctrl(node, "rotationConsistency", self._lbl("rotationConsistency"), self._ann("rotationConsistency"))
        _safe_attr_ctrl(node, "frechetSum", self._lbl("frechetSum"), self._ann("frechetSum"))
        cmds.setParent("..")
        cmds.setParent("..")

        # Weights
        cmds.frameLayout(label=self._tr("sec_weights"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "weightMode", self._lbl("weightMode"), self._ann("weightMode"))
        _safe_slider(node, "effectRadius", self._lbl("effectRadius"), 0.001, max(tgt_diag, 1.0), self._ann("effectRadius"), field_min=0.001, field_max=1e6)
        _safe_slider(node, "normExponent", self._lbl("normExponent"), 0.1, 8.0, self._ann("normExponent"), field_min=0.0, field_max=64.0)
        _safe_slider(node, "weightSmoothness", self._lbl("weightSmoothness"), 0.0, 2.0, self._ann("weightSmoothness"), field_min=0.0, field_max=5.0)
        _safe_attr_ctrl(node, "normaliseWeight", self._lbl("normaliseWeight"), self._ann("normaliseWeight"))
        _safe_attr_ctrl(node, "areaWeighted", self._lbl("areaWeighted"), self._ann("areaWeighted"))
        _safe_attr_ctrl(node, "neighbourWeighting", self._lbl("neighbourWeighting"), self._ann("neighbourWeighting"))
        cmds.setParent("..")
        cmds.setParent("..")

        # Ramps
        cmds.frameLayout(label=self._tr("sec_ramps"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=4)
        for attr in ("wcr", "wcs", "wcl"):
            cmds.text(label=self._lbl(attr), align="left", annotation=self._ann(attr))
            cmds.gradientControl(attribute="{0}.{1}".format(node, attr), height=44, annotation=self._ann(attr))
        cmds.setParent("..")
        cmds.setParent("..")

        # Connected probes (sparse multiIndices safe)
        cmds.frameLayout(label="{0} ({1})".format(self._tr("sec_probes"), len(indices)), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        for idx in indices:
            conns = cmds.listConnections("{0}.pm[{1}]".format(node, idx), source=True, destination=False) or []
            src_name = conns[0] if conns else ""
            w_plug = "{0}.prw[{1}]".format(node, idx)
            alias = cmds.aliasAttr(w_plug, query=True)
            lbl = alias if alias else "{0}_w".format(src_name or ("probe_{0}".format(idx)))
            cmds.rowLayout(numberOfColumns=3, adjustableColumn=1, columnWidth3=(295, 52, 64))
            cmds.attrFieldSliderGrp(label=lbl, minValue=0.0, maxValue=10.0, attribute=w_plug, columnWidth3=(135, 52, 100), annotation=self._ann("probe_weight"))
            cmds.button(label=self._tr("sel_one"), enable=bool(src_name), annotation=self._ann("sel_one"), command=lambda _x, sn=src_name: self.selectSingleProbe(sn))
            cmds.button(label=self._tr("remove"), annotation=self._ann("remove"), command=lambda _x, n=node, j=idx: self.deleteProbe(n, j))
            cmds.setParent("..")
            if dtype == "probeDeformerARAP":
                cr_plug = "{0}.prcr[{1}]".format(node, idx)
                cr_alias = cmds.aliasAttr(cr_plug, query=True) or "{0}_cr".format(src_name or ("probe_{0}".format(idx)))
                cmds.attrFieldSliderGrp(label=cr_alias, minValue=0.0, maxValue=5.0, attribute=cr_plug, columnWidth3=(145, 55, 130), annotation=self._ann("probe_cr"))
        cmds.setParent("..")
        cmds.setParent("..")

        # ARAP
        if dtype == "probeDeformerARAP":
            cmds.frameLayout(label=self._tr("sec_arap"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
            cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
            _safe_slider(node, "iteration", self._lbl("iteration"), 1, 20, self._ann("iteration"))
            _safe_attr_ctrl(node, "tetMode", self._lbl("tetMode"), self._ann("tetMode"))
            _safe_attr_ctrl(node, "constraintMode", self._lbl("constraintMode"), self._ann("constraintMode"))
            _safe_slider(node, "constraintWeight", self._lbl("constraintWeight"), 0.001, 100.0, self._ann("constraintWeight"), field_min=0.0, field_max=1e6)
            _safe_slider(node, "constraintRadius", self._lbl("constraintRadius"), 0.001, max(tgt_diag * 0.5, 1.0), self._ann("constraintRadius"), field_min=0.001, field_max=1e6)
            _safe_slider(node, "translationWeight", self._lbl("translationWeight"), 0.0, 1.0, self._ann("translationWeight"), field_min=0.0, field_max=1e6)
            _safe_attr_ctrl(node, "stiffnessMode", self._lbl("stiffnessMode"), self._ann("stiffnessMode"))
            cmds.button(label=self._tr("set_sup"), annotation=self._ann("set_sup"), command=lambda _x, n=node: self.setSupervisor(n))
            cmds.setParent("..")
            cmds.setParent("..")

        # Visualisation
        cmds.frameLayout(label=self._tr("sec_vis"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "visualisationMode", self._lbl("visualisationMode"), self._ann("visualisationMode"))
        _safe_slider(node, "visualisationMultiplier", self._lbl("visualisationMultiplier"), 0.001, 100.0, self._ann("visualisationMultiplier"))
        cmds.setParent("..")
        cmds.setParent("..")

        cmds.setParent(self._childLayout)

    def selectTargetMesh(self, node):
        tgt_tr = self._get_target_transform(node)
        if not tgt_tr:
            cmds.warning(self._tr("warn_no_target").format(node))
            return None
        cmds.selectMode(object=True)
        cmds.select(tgt_tr, replace=True)
        _notify(self._tr("msg_sel_target").format(tgt_tr.rsplit("|", 1)[-1]))
        return tgt_tr

    def selectSingleProbe(self, probe_name):
        if not probe_name or not cmds.objExists(probe_name):
            return None
        long_p = (cmds.ls(probe_name, long=True) or [probe_name])[0]
        cmds.selectMode(object=True)
        cmds.select(long_p, replace=True)
        if not cmds.about(batch=True):
            try:
                cmds.setToolTo("Move")
            except Exception:
                pass
        return long_p

    def _selection_center(self, items=None):
        if items is None:
            items = cmds.ls(selection=True, flatten=True) or []
        if not items:
            return None
        try:
            bb = cmds.exactWorldBoundingBox(items)
            return (0.5 * (bb[0] + bb[3]), 0.5 * (bb[1] + bb[4]), 0.5 * (bb[2] + bb[5]))
        except Exception:
            return None

    def createAndAddProbe(self, node, deformerType):
        if not self._require_node(node):
            return None
        if not _ensure_plugin_loaded("probeLocator"):
            return None
        tgt = self._get_target_transform(node)
        tgt_diag = _bbox_diag(tgt, default=10.0)
        center = self._selection_center()
        if center is None and tgt:
            center = self._selection_center([tgt])
        # Avoid stacking directly on top of an existing probe handle
        if center is not None:
            existing_pos = []
            for idx in cmds.getAttr(node + ".pm", multiIndices=True) or []:
                for c in cmds.listConnections("{0}.pm[{1}]".format(node, idx), source=True, destination=False) or []:
                    try:
                        p = cmds.xform(c, q=True, ws=True, t=True)
                        existing_pos.append(p)
                    except Exception:
                        pass
            cx, cy, cz = center
            step = max(0.25, 0.08 * tgt_diag)
            while any(((cx - p[0]) ** 2 + (cy - p[1]) ** 2 + (cz - p[2]) ** 2) < (1e-3 * step) ** 2 for p in existing_pos):
                cx += step
            center = (cx, cy, cz)
        cmds.undoInfo(openChunk=True)
        try:
            loc_shape = cmds.createNode("probeLocator")
            parents = cmds.listRelatives(loc_shape, parent=True, fullPath=True) or []
            loc_tr = parents[0] if parents else loc_shape
            if center is not None:
                try:
                    cmds.xform(loc_tr, worldSpace=True, translation=center)
                except Exception:
                    pass
            try:
                ls = max(0.1, 0.05 * tgt_diag)
                cmds.setAttr(loc_shape + ".localScale", ls, ls, ls, type="double3")
            except Exception:
                pass
            self.addProbe(node, deformerType, [loc_tr])
            cmds.selectMode(object=True)
            cmds.select(loc_tr, replace=True)
            if not cmds.about(batch=True):
                try:
                    cmds.setToolTo("Move")
                except Exception:
                    pass
            _notify(self._tr("msg_new_probe").format(loc_tr.rsplit("|", 1)[-1], node))
            self.updateUI()
            return loc_tr
        finally:
            cmds.undoInfo(closeChunk=True)

    def selectProbes(self, node):
        if not node or not cmds.objExists(node):
            return []
        indices = cmds.getAttr(node + ".pm", multiIndices=True) or []
        probes = []
        seen = set()
        for idx in indices:
            conns = cmds.listConnections("{0}.pm[{1}]".format(node, idx), source=True, destination=False) or []
            for c in conns:
                long_c = (cmds.ls(c, long=True) or [c])[0]
                if long_c not in seen:
                    seen.add(long_c)
                    probes.append(long_c)
        if not probes:
            cmds.warning(self._tr("warn_no_probes").format(node))
            return []
        cmds.selectMode(object=True)
        cmds.select(probes, replace=True)
        if not cmds.about(batch=True):
            try:
                cmds.setToolTo("Move")
            except Exception:
                pass
        _notify(self._tr("msg_sel_probes").format(len(probes), node))
        return probes

    def _apply_preset(self, node, preset):
        if not self._require_node(node):
            return
        presets = {
            "lie": (("blendMode", 0),),
            "sse": (("blendMode", 1),),
            "linear": (("blendMode", 10),),
            "cotan": (("weightMode", 17),),
        }
        skipped = []
        cmds.undoInfo(openChunk=True)
        try:
            for attr, val in presets.get(preset, ()):
                if not _set_if_free("{0}.{1}".format(node, attr), val):
                    skipped.append(attr)
        finally:
            cmds.undoInfo(closeChunk=True)
        if skipped:
            cmds.warning(self._tr("warn_preset_skipped").format(", ".join(skipped)))

    def initPlugin(self, deformerType):
        if deformerType == "probeLocator":
            if not _ensure_plugin_loaded("probeLocator"):
                return None
            center = self._selection_center()
            cmds.undoInfo(openChunk=True)
            try:
                loc_shape = cmds.createNode("probeLocator")
                parents = cmds.listRelatives(loc_shape, parent=True, fullPath=True) or []
                loc_tr = parents[0] if parents else loc_shape
                if center is not None:
                    try:
                        cmds.xform(loc_tr, worldSpace=True, translation=center)
                    except Exception:
                        pass
                return loc_tr
            finally:
                cmds.undoInfo(closeChunk=True)

        if not _ensure_plugin_loaded(deformerType):
            return None
        probes, target, state = self._resolve_create_selection()
        if state == "none":
            cmds.warning(self._tr("warn_sel"))
            return None
        cmds.undoInfo(openChunk=True)
        try:
            cmds.select(target, replace=True)
            node = cmds.deformer(type=deformerType)[0]
            cmds.makePaintable(deformerType, "weights", attrType="multiFloat", shapeMode="deformer")
            if probes:
                self.addProbe(node, deformerType, probes)
            _notify(self._tr("msg_created").format(deformerType, node))
            self.updateUI()
            return node
        finally:
            cmds.undoInfo(closeChunk=True)

    def addProbe(self, node, deformerType, newProbes):
        existing = cmds.getAttr(node + ".pm", multiIndices=True) or []
        next_idx = (max(existing) + 1) if existing else 0
        for offset, tr in enumerate(newProbes):
            idx = next_idx + offset
            # Materialize initial pose & probe attributes BEFORE connecting live worldMatrix
            mat = cmds.getAttr(tr + ".worldMatrix[0]")
            cmds.setAttr("{0}.ipm[{1}]".format(node, idx), mat, type="matrix")
            cmds.setAttr("{0}.prw[{1}]".format(node, idx), 1.0)
            safe_name = tr.replace("|", "_").replace(":", "_")
            cmds.aliasAttr("{0}_weight{1}".format(safe_name, idx), "{0}.prw[{1}]".format(node, idx))
            if deformerType == "probeDeformerARAP":
                cmds.setAttr("{0}.prcr[{1}]".format(node, idx), 1.0)
                cmds.aliasAttr("{0}_cr{1}".format(safe_name, idx), "{0}.prcr[{1}]".format(node, idx))
            cmds.connectAttr(tr + ".worldMatrix[0]", "{0}.pm[{1}]".format(node, idx), force=True)

    def addSelectedProbe(self, node, deformerType):
        newProbes = cmds.ls(selection=True, type="transform") or []
        if not newProbes:
            cmds.warning(self._tr("warn_probe"))
            return
        cmds.undoInfo(openChunk=True)
        try:
            self.addProbe(node, deformerType, newProbes)
            self.updateUI()
        finally:
            cmds.undoInfo(closeChunk=True)

    def resetProbeRestPose(self, node):
        if not self._require_node(node):
            return
        indices = cmds.getAttr(node + ".pm", multiIndices=True) or []
        cmds.undoInfo(openChunk=True)
        try:
            for idx in indices:
                conns = cmds.listConnections("{0}.pm[{1}]".format(node, idx), source=True, destination=False) or []
                if conns:
                    mat = cmds.getAttr(conns[0] + ".worldMatrix[0]")
                    cmds.setAttr("{0}.ipm[{1}]".format(node, idx), mat, type="matrix")
            cmds.dgdirty(node)
            _notify(self._tr("msg_reset").format(node))
        finally:
            cmds.undoInfo(closeChunk=True)

    def restoreHandles(self, node):
        if not self._require_node(node):
            return (0, 0)
        restored = 0
        skipped = 0
        cmds.undoInfo(openChunk=True)
        try:
            for idx in cmds.getAttr(node + ".pm", multiIndices=True) or []:
                conns = cmds.listConnections("{0}.pm[{1}]".format(node, idx), source=True, destination=False) or []
                if not conns:
                    continue
                src = conns[0]
                chans = (".tx", ".ty", ".tz", ".rx", ".ry", ".rz")
                if not all(cmds.getAttr(src + a, settable=True) for a in chans if cmds.objExists(src + a)):
                    skipped += 1
                    continue
                mat = cmds.getAttr("{0}.ipm[{1}]".format(node, idx))
                cmds.xform(src, worldSpace=True, matrix=mat)
                restored += 1
        finally:
            cmds.undoInfo(closeChunk=True)
        _notify(self._tr("msg_restored").format(restored, skipped))
        return (restored, skipped)

    def setSupervisor(self, node):
        meshes = cmds.ls(selection=True, type="transform") or []
        if not meshes:
            return
        cmds.undoInfo(openChunk=True)
        try:
            for i, m in enumerate(meshes):
                shape = _get_mesh_shape(m)
                if shape:
                    cmds.connectAttr(shape + ".outMesh", "{0}.supervisedMesh[{1}]".format(node, i), force=True)
            self.updateUI()
        finally:
            cmds.undoInfo(closeChunk=True)

    def deleteProbe(self, node, logical_idx):
        plug = "{0}.pm[{1}]".format(node, logical_idx)
        cmds.undoInfo(openChunk=True)
        try:
            srcs = cmds.listConnections(plug, plugs=True, source=True, destination=False) or []
            for s in srcs:
                cmds.disconnectAttr(s, plug)
            for attr in ("pm", "ipm", "prw", "prcr"):
                ap = "{0}.{1}[{2}]".format(node, attr, logical_idx)
                if cmds.objExists(ap):
                    try:
                        cmds.removeMultiInstance(ap, b=True)
                    except Exception:
                        pass
            self.updateUI()
        finally:
            cmds.undoInfo(closeChunk=True)

    def deleteNode(self, node):
        if cmds.objExists(node):
            cmds.undoInfo(openChunk=True)
            try:
                cmds.delete(node)
            finally:
                cmds.undoInfo(closeChunk=True)
        self.updateUI()

    def updateUI(self):
        if cmds.about(batch=True) or not self._childLayout:
            return
        if getattr(self, "_refresh_pending", False):
            return
        self._refresh_pending = True
        cmds.evalDeferred(self._refresh_now, lowestPriority=True)

    def _refresh_now(self):
        self._refresh_pending = False
        if cmds.about(batch=True) or not cmds.window(self.uiID, exists=True) or not self._childLayout:
            return
        if cmds.columnLayout(self._childLayout, exists=True):
            cmds.deleteUI(self._childLayout)
        self.createUISet()


def show():
    return UI_ProbeDeformer()
