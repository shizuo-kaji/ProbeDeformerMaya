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
            "1. Create or select one or more probe transforms (e.g. probeLocator).\n"
            "2. Shift-select the target mesh to deform.\n"
            "3. Click a Create button below and move/rotate/scale the probes."
        ),
        "create_basic": "Create probeDeformer",
        "create_arap": "Create probeDeformerARAP",
        "create_loc": "Create Probe Locator",
        "paint": "Paint Weights",
        "vcol": "Toggle Vertex Color",
        "refresh": "Refresh",
        "lang_btn": "日本語",
        "select": "Select",
        "add_probe": "Add Selection as Probes",
        "reset_pose": "Reset Rest Pose",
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
        "warn_sel": "Select probe transforms first, then Shift-select the target mesh (or select the target mesh alone).",
        "warn_probe": "Select one or more transforms to add as probes.",
        "warn_missing": "Plugin '{0}' could not be loaded for Maya {1}. Build it with 'python build.py' or check MAYA_PLUG_IN_PATH.",
        "msg_created": "Created {0}: {1}",
        "msg_reset": "Updated rest probe transforms for {0}",
        "menu_create": "Create",
        "menu_samples": "Samples",
        "confirm_sample": "Open sample scene '{0}'?\nUnsaved changes in the current scene will be lost.",
        "warn_no_sample": "Sample scene not found: {0}",
    },
    "ja": {
        "title": "Probe Deformer",
        "how_title": "使い方",
        "how_body": (
            "1. プローブ用のトランスフォーム（probeLocator 等）を作成または選択します。\n"
            "2. Shift キーを押しながら変形対象メッシュを選択します。\n"
            "3. 下の「作成」ボタンを押し、プローブを移動・回転・拡大縮小します。"
        ),
        "create_basic": "probeDeformer を作成",
        "create_arap": "probeDeformerARAP を作成",
        "create_loc": "probeLocator を作成",
        "paint": "ウェイトペイント",
        "vcol": "頂点カラー表示切替",
        "refresh": "更新",
        "lang_btn": "EN",
        "select": "選択",
        "add_probe": "選択をプローブ追加",
        "reset_pose": "初期ポーズ更新",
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
        "warn_sel": "プローブ → 対象メッシュの順に選択してください（対象メッシュ単体でも作成できます）。",
        "warn_probe": "追加するプローブのトランスフォームを選択してください。",
        "warn_missing": "プラグイン '{0}' を Maya {1} で読み込めませんでした。'python build.py' でビルドするか MAYA_PLUG_IN_PATH を確認してください。",
        "msg_created": "{0} を作成しました: {1}",
        "msg_reset": "{0} の初期プローブ姿勢を更新しました",
        "menu_create": "Create",
        "menu_samples": "サンプル",
        "confirm_sample": "サンプルシーン '{0}' を開きますか？\n現在のシーンの未保存の変更は失われます。",
        "warn_no_sample": "サンプルシーンが見つかりません: {0}",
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


def _safe_attr_ctrl(node, attr, label):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        cmds.attrControlGrp(label=label, attribute=plug)


def _safe_slider(node, attr, label, mn, mx):
    plug = "{0}.{1}".format(node, attr)
    if cmds.objExists(plug):
        cmds.attrFieldSliderGrp(
            label=label, attribute=plug, minValue=mn, maxValue=mx, columnWidth3=(155, 65, 160)
        )


def _toggle_vertex_colors():
    targets = cmds.ls(selection=True, type="transform") or []
    if not targets:
        for dt in DEFORMER_TYPES:
            if cmds.pluginInfo(dt, query=True, loaded=True):
                for n in cmds.ls(type=dt) or []:
                    geoms = cmds.deformer(n, query=True, geometry=True) or []
                    targets.extend(geoms)
    for t in targets:
        shape = _get_mesh_shape(t)
        if not shape:
            continue
        cur = cmds.getAttr(shape + ".displayColors")
        cmds.setAttr(shape + ".displayColors", not cur)
        if not cur:
            try:
                cmds.polyOptions(shape, colorShadedDisplay=True, colorMaterialChannel="emission")
            except Exception:
                pass


class UI_ProbeDeformer(object):
    uiID = "ProbeDeformer"
    title = "ProbeDeformerPlugin"

    def __init__(self):
        self.lang = _get_lang()
        self._childLayout = None
        for dtype in DEFORMER_TYPES + ["probeLocator"]:
            _ensure_plugin_loaded(dtype, quiet=True)
        if not cmds.about(batch=True):
            self._build_window()

    def _tr(self, key):
        return _TEXT[self.lang][key]

    def _build_window(self):
        if cmds.window(self.uiID, exists=True):
            cmds.deleteUI(self.uiID)
        win = cmds.window(
            self.uiID,
            title=self._tr("title"),
            menuBar=True,
            widthHeight=(500, 620),
            sizeable=True,
        )
        cmds.menu(label=self._tr("menu_create"), tearOff=True)
        for dtype in DEFORMER_TYPES + ["probeLocator"]:
            cmds.menuItem(label=dtype, command=lambda _x, dt=dtype: self.initPlugin(dt))
        self._build_samples_menu()

        self._root = cmds.formLayout(numberOfDivisions=100)
        self._header = cmds.columnLayout(adjustableColumn=True, rowSpacing=4)

        cmds.rowLayout(numberOfColumns=3, adjustableColumn=1)
        cmds.text(label="<b>Probe Deformer</b>  (Maya 2014–2027)", align="left")
        cmds.button(label=self._tr("refresh"), width=72, command=lambda _x: self.updateUI())
        cmds.button(label=self._tr("lang_btn"), width=72, command=lambda _x: self._toggle_lang())
        cmds.setParent("..")

        cmds.frameLayout(label=self._tr("how_title"), collapsable=True, collapse=True, marginWidth=6, marginHeight=4)
        cmds.text(label=self._tr("how_body"), align="left")
        cmds.setParent("..")

        cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(235, 235))
        cmds.button(
            label=self._tr("create_basic"),
            height=28,
            backgroundColor=(0.24, 0.42, 0.56),
            command=lambda _x: self.initPlugin("probeDeformer"),
        )
        cmds.button(
            label=self._tr("create_arap"),
            height=28,
            backgroundColor=(0.28, 0.48, 0.40),
            command=lambda _x: self.initPlugin("probeDeformerARAP"),
        )
        cmds.setParent("..")

        cmds.rowLayout(numberOfColumns=3, columnWidth3=(155, 155, 155))
        cmds.button(label=self._tr("create_loc"), command=lambda _x: self.initPlugin("probeLocator"))
        cmds.button(label=self._tr("paint"), command=lambda _x: self._paint_weights())
        cmds.button(label=self._tr("vcol"), command=lambda _x: _toggle_vertex_colors())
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
        cmds.showWindow(win)

    def _toggle_lang(self):
        self.lang = "ja" if self.lang == "en" else "en"
        cmds.optionVar(stringValue=(OPT_LANG, self.lang))
        self._build_window()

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
        sel = cmds.ls(selection=True, long=True) or []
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
            if target_node and cmds.objExists(target_node) and cmds.nodeType(target_node) in deformer_types:
                candidates.append((cmds.nodeType(target_node), target_node))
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

    def _build_node_card(self, node, dtype):
        cmds.setParent(self._childLayout)
        cmds.frameLayout(
            label="{0}  [{1}]".format(node, dtype),
            collapsable=True,
            collapse=False,
            marginWidth=6,
            marginHeight=6,
        )
        cmds.columnLayout(adjustableColumn=True, rowSpacing=4)

        # Header buttons
        cmds.rowLayout(numberOfColumns=4, columnWidth4=(64, 152, 130, 70))
        cmds.button(label=self._tr("select"), command=lambda _x, n=node: cmds.select(n, replace=True))
        cmds.button(label=self._tr("add_probe"), command=lambda _x, n=node, dt=dtype: self.addSelectedProbe(n, dt))
        cmds.button(label=self._tr("reset_pose"), command=lambda _x, n=node: self.resetProbeRestPose(n))
        cmds.button(label=self._tr("delete"), backgroundColor=(0.52, 0.24, 0.24), command=lambda _x, n=node: self.deleteNode(n))
        cmds.setParent("..")

        # Presets
        cmds.rowLayout(numberOfColumns=5, columnWidth5=(74, 82, 92, 82, 92))
        cmds.text(label=self._tr("presets"), align="left")
        cmds.button(label=self._tr("p_lie"), command=lambda _x, n=node: self._apply_preset(n, "lie"))
        cmds.button(label=self._tr("p_se"), command=lambda _x, n=node: self._apply_preset(n, "sse"))
        cmds.button(label=self._tr("p_linear"), command=lambda _x, n=node: self._apply_preset(n, "linear"))
        cmds.button(label=self._tr("p_cotan"), command=lambda _x, n=node: self._apply_preset(n, "cotan"))
        cmds.setParent("..")

        # Basic
        cmds.frameLayout(label=self._tr("sec_basic"), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "envelope", "Envelope")
        _safe_attr_ctrl(node, "blendMode", "Blend Mode")
        _safe_attr_ctrl(node, "worldMode", "World Mode")
        _safe_attr_ctrl(node, "rotationConsistency", "Rotation Consistency")
        _safe_attr_ctrl(node, "frechetSum", "Frechet Sum")
        cmds.setParent("..")
        cmds.setParent("..")

        # Weights
        cmds.frameLayout(label=self._tr("sec_weights"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "weightMode", "Weight Mode")
        _safe_slider(node, "effectRadius", "Effect Radius", 0.001, 20.0)
        _safe_slider(node, "normExponent", "Norm Exponent", 0.1, 8.0)
        _safe_attr_ctrl(node, "normaliseWeight", "Normalise Weight")
        _safe_attr_ctrl(node, "areaWeighted", "Area Weight")
        _safe_attr_ctrl(node, "neighbourWeighting", "Neighbour Weighting")
        cmds.setParent("..")
        cmds.setParent("..")

        # Ramps
        cmds.frameLayout(label=self._tr("sec_ramps"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=4)
        for attr, lbl in (("wcr", "Rotation Curve"), ("wcs", "Shear Curve"), ("wcl", "Translation Curve")):
            cmds.text(label=lbl, align="left")
            cmds.gradientControl(attribute="{0}.{1}".format(node, attr), height=44)
        cmds.setParent("..")
        cmds.setParent("..")

        # Connected probes (sparse multiIndices safe)
        indices = cmds.getAttr(node + ".pm", multiIndices=True) or []
        cmds.frameLayout(label="{0} ({1})".format(self._tr("sec_probes"), len(indices)), collapsable=True, collapse=False, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        for idx in indices:
            conns = cmds.listConnections("{0}.pm[{1}]".format(node, idx), source=True, destination=False) or []
            src_name = conns[0] if conns else "probe_{0}".format(idx)
            w_plug = "{0}.prw[{1}]".format(node, idx)
            alias = cmds.aliasAttr(w_plug, query=True)
            lbl = alias if alias else "{0}_w".format(src_name)
            cmds.rowLayout(numberOfColumns=2, adjustableColumn=1, columnWidth2=(340, 72))
            cmds.attrFieldSliderGrp(label=lbl, minValue=0.0, maxValue=10.0, attribute=w_plug, columnWidth3=(145, 55, 130))
            cmds.button(label=self._tr("remove"), command=lambda _x, n=node, j=idx: self.deleteProbe(n, j))
            cmds.setParent("..")
            if dtype == "probeDeformerARAP":
                cr_plug = "{0}.prcr[{1}]".format(node, idx)
                cr_alias = cmds.aliasAttr(cr_plug, query=True) or "{0}_cr".format(src_name)
                cmds.attrFieldSliderGrp(label=cr_alias, minValue=0.0, maxValue=5.0, attribute=cr_plug, columnWidth3=(145, 55, 130))
        cmds.setParent("..")
        cmds.setParent("..")

        # ARAP
        if dtype == "probeDeformerARAP":
            cmds.frameLayout(label=self._tr("sec_arap"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
            cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
            _safe_slider(node, "iteration", "Iteration", 1, 20)
            _safe_attr_ctrl(node, "tetMode", "Tet Mode")
            _safe_attr_ctrl(node, "constraintMode", "Constraint Mode")
            _safe_slider(node, "constraintWeight", "Constraint Weight", 0.001, 100.0)
            _safe_slider(node, "constraintRadius", "Constraint Radius", 0.001, 10.0)
            _safe_slider(node, "translationWeight", "Translation Weight", 0.0, 1.0)
            _safe_attr_ctrl(node, "stiffnessMode", "Stiffness Mode")
            cmds.button(label=self._tr("set_sup"), command=lambda _x, n=node: self.setSupervisor(n))
            cmds.setParent("..")
            cmds.setParent("..")

        # Visualisation
        cmds.frameLayout(label=self._tr("sec_vis"), collapsable=True, collapse=True, marginWidth=4, marginHeight=4)
        cmds.columnLayout(adjustableColumn=True, rowSpacing=2)
        _safe_attr_ctrl(node, "visualisationMode", "Visualisation")
        _safe_slider(node, "visualisationMultiplier", "Multiplier", 0.001, 100.0)
        cmds.setParent("..")
        cmds.setParent("..")

        cmds.setParent(self._childLayout)

    def _apply_preset(self, node, preset):
        cmds.undoInfo(openChunk=True)
        try:
            if preset == "lie":
                cmds.setAttr(node + ".blendMode", 0)
            elif preset == "sse":
                cmds.setAttr(node + ".blendMode", 1)
            elif preset == "linear":
                cmds.setAttr(node + ".blendMode", 10)
            elif preset == "cotan":
                cmds.setAttr(node + ".weightMode", 17)
        except Exception as exc:
            cmds.warning(str(exc))
        finally:
            cmds.undoInfo(closeChunk=True)

    def initPlugin(self, deformerType):
        if deformerType == "probeLocator":
            if not _ensure_plugin_loaded("probeLocator"):
                return None
            loc_shape = cmds.createNode("probeLocator")
            parents = cmds.listRelatives(loc_shape, parent=True, fullPath=True) or []
            return parents[0] if parents else loc_shape

        if not _ensure_plugin_loaded(deformerType):
            return None
        transforms = cmds.ls(selection=True, type="transform") or []
        if not transforms:
            cmds.warning(self._tr("warn_sel"))
            return None
        cmds.undoInfo(openChunk=True)
        try:
            cmds.select(transforms[-1], replace=True)
            node = cmds.deformer(type=deformerType)[0]
            cmds.makePaintable(deformerType, "weights", attrType="multiFloat", shapeMode="deformer")
            if len(transforms) > 1:
                self.addProbe(node, deformerType, transforms[:-1])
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
        if cmds.columnLayout(self._childLayout, exists=True):
            cmds.deleteUI(self._childLayout)
        self.createUISet()


def show():
    return UI_ProbeDeformer()
