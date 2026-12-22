# -*- coding: utf-8 -*-
from __future__ import print_function, division

"""
Probe locator plugin for Autodesk Maya (Maya 2014 - 2027).

Uses Python API 2.0 + Viewport 2.0 MUIDrawManager when available (Maya 2016 - 2027),
with a safe lazy-initialized legacy OpenGL fallback for older Maya versions.
"""

NODE_NAME = "probeLocator"
NODE_ID = 0x00000111
DRAW_CLASSIFICATION = "drawdb/geometry/probeLocator"
DRAW_REGISTRANT_ID = "probeLocatorRegistrantId"

try:
    import maya.api.OpenMaya as om2
    import maya.api.OpenMayaUI as omui2
    import maya.api.OpenMayaRender as omr2
    _USE_API2 = hasattr(omr2, "MPxDrawOverride") and hasattr(omui2, "MPxLocatorNode")
except Exception:
    _USE_API2 = False


if _USE_API2:
    def maya_useNewAPI():
        pass

    class ProbeLocatorData(om2.MUserData):
        def __init__(self):
            om2.MUserData.__init__(self, False)
            self.size = 1.0
            self.selected = False

    class ProbeLocator(omui2.MPxLocatorNode):
        id = om2.MTypeId(NODE_ID)
        drawDbClassification = DRAW_CLASSIFICATION
        drawRegistrantId = DRAW_REGISTRANT_ID
        aSize = om2.MObject()

        def __init__(self):
            omui2.MPxLocatorNode.__init__(self)

        def isBounded(self):
            return True

        def boundingBox(self):
            size = 1.0
            try:
                plug = om2.MPlug(self.thisMObject(), ProbeLocator.aSize)
                size = max(1e-4, float(plug.asDouble()))
            except Exception:
                pass
            return om2.MBoundingBox(
                om2.MPoint(-size, -size, -size),
                om2.MPoint(size, size, size),
            )

        @staticmethod
        def creator():
            return ProbeLocator()

        @staticmethod
        def initialize():
            nAttr = om2.MFnNumericAttribute()
            ProbeLocator.aSize = nAttr.create("size", "sz", om2.MFnNumericData.kDouble, 1.0)
            nAttr.setMin(0.001)
            nAttr.keyable = True
            nAttr.storable = True
            omui2.MPxLocatorNode.addAttribute(ProbeLocator.aSize)

    class ProbeLocatorDrawOverride(omr2.MPxDrawOverride):
        def __init__(self, obj):
            omr2.MPxDrawOverride.__init__(self, obj, None, False)

        @staticmethod
        def creator(obj):
            return ProbeLocatorDrawOverride(obj)

        def supportedDrawAPIs(self):
            return omr2.MRenderer.kAllDevices

        def isBounded(self, objPath, cameraPath):
            return True

        def boundingBox(self, objPath, cameraPath):
            size = 1.0
            try:
                node = objPath.node()
                plug = om2.MPlug(node, ProbeLocator.aSize)
                size = max(1e-4, float(plug.asDouble()))
            except Exception:
                pass
            return om2.MBoundingBox(
                om2.MPoint(-size, -size, -size),
                om2.MPoint(size, size, size),
            )

        def prepareForDraw(self, objPath, cameraPath, frameContext, oldData):
            data = oldData if isinstance(oldData, ProbeLocatorData) else ProbeLocatorData()
            try:
                node = objPath.node()
                plug = om2.MPlug(node, ProbeLocator.aSize)
                data.size = max(1e-4, float(plug.asDouble()))
            except Exception:
                data.size = 1.0
            status = omr2.MGeometryUtilities.displayStatus(objPath)
            data.selected = status in (
                omr2.MGeometryUtilities.kLead,
                omr2.MGeometryUtilities.kActive,
                omr2.MGeometryUtilities.kActiveComponent,
            )
            return data

        def hasUIDrawables(self):
            return True

        def addUIDrawables(self, objPath, drawManager, frameContext, data):
            if not isinstance(data, ProbeLocatorData):
                return
            s = data.size
            t = s * 0.14
            drawManager.beginDrawable()
            drawManager.setLineWidth(2.0 if data.selected else 1.5)

            # X axis (red)
            drawManager.setColor(om2.MColor((1.0, 0.25, 0.25, 1.0)))
            drawManager.line(om2.MPoint(-s, 0.0, 0.0), om2.MPoint(s, 0.0, 0.0))
            drawManager.line(om2.MPoint(s, 0.0, 0.0), om2.MPoint(s - t, t * 0.5, 0.0))
            drawManager.line(om2.MPoint(s, 0.0, 0.0), om2.MPoint(s - t, -t * 0.5, 0.0))

            # Y axis (green)
            drawManager.setColor(om2.MColor((0.25, 1.0, 0.35, 1.0)))
            drawManager.line(om2.MPoint(0.0, -s, 0.0), om2.MPoint(0.0, s, 0.0))
            drawManager.line(om2.MPoint(0.0, s, 0.0), om2.MPoint(t * 0.5, s - t, 0.0))
            drawManager.line(om2.MPoint(0.0, s, 0.0), om2.MPoint(-t * 0.5, s - t, 0.0))

            # Z axis (blue)
            drawManager.setColor(om2.MColor((0.3, 0.55, 1.0, 1.0)))
            drawManager.line(om2.MPoint(0.0, 0.0, -s), om2.MPoint(0.0, 0.0, s))
            drawManager.line(om2.MPoint(0.0, 0.0, s), om2.MPoint(0.0, t * 0.5, s - t))
            drawManager.line(om2.MPoint(0.0, 0.0, s), om2.MPoint(0.0, -t * 0.5, s - t))

            # Outer subtle ring / sphere highlight
            ring_color = (1.0, 0.9, 0.3, 0.9) if data.selected else (0.75, 0.75, 0.75, 0.55)
            drawManager.setColor(om2.MColor(ring_color))
            drawManager.setLineWidth(1.0)
            drawManager.circle(om2.MPoint(0.0, 0.0, 0.0), om2.MVector(1.0, 0.0, 0.0), s * 0.45)
            drawManager.circle(om2.MPoint(0.0, 0.0, 0.0), om2.MVector(0.0, 1.0, 0.0), s * 0.45)
            drawManager.circle(om2.MPoint(0.0, 0.0, 0.0), om2.MVector(0.0, 0.0, 1.0), s * 0.45)

            drawManager.endDrawable()

    def initializePlugin(obj):
        plugin = om2.MFnPlugin(obj, "Shizuo KAJI", "0.3", "Any")
        plugin.registerNode(
            NODE_NAME,
            ProbeLocator.id,
            ProbeLocator.creator,
            ProbeLocator.initialize,
            om2.MPxNode.kLocatorNode,
            ProbeLocator.drawDbClassification,
        )
        omr2.MDrawRegistry.registerDrawOverrideCreator(
            ProbeLocator.drawDbClassification,
            ProbeLocator.drawRegistrantId,
            ProbeLocatorDrawOverride.creator,
        )

    def uninitializePlugin(obj):
        plugin = om2.MFnPlugin(obj)
        omr2.MDrawRegistry.deregisterDrawOverrideCreator(
            ProbeLocator.drawDbClassification,
            ProbeLocator.drawRegistrantId,
        )
        plugin.deregisterNode(ProbeLocator.id)

else:
    import maya.OpenMaya as OpenMaya
    import maya.OpenMayaMPx as OpenMayaMPx
    import maya.OpenMayaRender as OpenMayaRender

    class ProbeLocatorLegacy(OpenMayaMPx.MPxLocatorNode):
        id = OpenMaya.MTypeId(NODE_ID)

        def __init__(self):
            OpenMayaMPx.MPxLocatorNode.__init__(self)

        def draw(self, view, path, style, status):
            renderer = OpenMayaRender.MHardwareRenderer.theRenderer()
            if renderer is None:
                return
            gl = renderer.glFunctionTable()
            if gl is None:
                return
            view.beginGL()
            gl.glBegin(OpenMayaRender.MGL_LINES)
            gl.glColor3f(1.0, 0.0, 0.0)
            gl.glVertex3f(-1.0, 0.0, 0.0)
            gl.glVertex3f(1.0, 0.0, 0.0)
            gl.glColor3f(0.0, 1.0, 0.0)
            gl.glVertex3f(0.0, -1.0, 0.0)
            gl.glVertex3f(0.0, 1.0, 0.0)
            gl.glColor3f(0.0, 0.0, 1.0)
            gl.glVertex3f(0.0, 0.0, -1.0)
            gl.glVertex3f(0.0, 0.0, 1.0)
            gl.glEnd()
            view.endGL()

    def nodeCreator():
        return OpenMayaMPx.asMPxPtr(ProbeLocatorLegacy())

    def nodeInitializer():
        pass

    def initializePlugin(obj):
        plugin = OpenMayaMPx.MFnPlugin(obj, "Shizuo KAJI", "0.3", "Any")
        plugin.registerNode(
            NODE_NAME,
            ProbeLocatorLegacy.id,
            nodeCreator,
            nodeInitializer,
            OpenMayaMPx.MPxNode.kLocatorNode,
        )

    def uninitializePlugin(obj):
        plugin = OpenMayaMPx.MFnPlugin(obj)
        plugin.deregisterNode(ProbeLocatorLegacy.id)
