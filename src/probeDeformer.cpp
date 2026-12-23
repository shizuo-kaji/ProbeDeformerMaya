/**
 * @file probeDeformer.cpp
 * @brief Probe Deformer plugin for Maya
 * @section LICENSE The MIT License
 * @section requirements: Eigen 3, Maya SDK, AffineLib
 * @version 0.30
 * @date 2026
 * @author Shizuo KAJI
 */

#include "mayaHeaders.h"
#include "probeDeformer.h"

#include <algorithm>
#include <cmath>

using namespace Eigen;
using namespace AffineLib;
using namespace Tetrise;

MTypeId probeDeformerNode::id(0x00000103);
MString probeDeformerNode::nodeName("probeDeformer");
MObject probeDeformerNode::aMatrix;
MObject probeDeformerNode::aInitMatrix;
MObject probeDeformerNode::aWorldMode;
MObject probeDeformerNode::aBlendMode;
MObject probeDeformerNode::aWeightMode;
MObject probeDeformerNode::aWeightCurveR;
MObject probeDeformerNode::aWeightCurveS;
MObject probeDeformerNode::aWeightCurveL;
MObject probeDeformerNode::aEffectRadius;
MObject probeDeformerNode::aRotationConsistency;
MObject probeDeformerNode::aFrechetSum;
MObject probeDeformerNode::aNormExponent;
MObject probeDeformerNode::aProbeWeight;
MObject probeDeformerNode::aVisualisationMode;
MObject probeDeformerNode::aComputeWeight;
MObject probeDeformerNode::aVisualisationMultiplier;
MObject probeDeformerNode::aNormaliseWeight;
MObject probeDeformerNode::aAreaWeighted;
MObject probeDeformerNode::aNeighbourWeighting;
MObject probeDeformerNode::aWeightSmoothness;
MObject probeDeformerNode::aAlgorithmVersion;

void* probeDeformerNode::creator() { return new probeDeformerNode; }

MStatus probeDeformerNode::deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex) {
    MObject thisNode = thisMObject();
    MStatus status;
    syncMayaOpenMPThreads();

    float env = data.inputValue(envelope).asFloat();
    if (env <= 0.0f) {
        return MS::kSuccess;
    }

    bool worldMode = data.inputValue(aWorldMode).asBool();
    bool areaWeighted = data.inputValue(aAreaWeighted).asBool();
    short blendMode = data.inputValue(aBlendMode).asShort();
    short weightMode = data.inputValue(aWeightMode).asShort();
    short visualisationMode = data.inputValue(aVisualisationMode).asShort();
    double effectRadius = std::max(data.inputValue(aEffectRadius).asDouble(), 1e-8);
    double normExponent = data.inputValue(aNormExponent).asDouble();
    double weightSmoothness = std::max(0.0, data.inputValue(aWeightSmoothness).asDouble());
    short algorithmVersion = data.inputValue(aAlgorithmVersion).asShort();
    const bool modern = (algorithmVersion >= 1);
    bool rotationConsistencyVal = data.inputValue(aRotationConsistency).asBool();
    bool frechetSum = data.inputValue(aFrechetSum).asBool();
    double visualisationMultiplier = data.inputValue(aVisualisationMultiplier).asDouble();

    if (!data.isClean(aComputeWeight)) {
        ++weightGen;
        data.setClean(aComputeWeight);
    }

    if (blendMode == BM_OFF) {
        return MS::kSuccess;
    }

    MArrayDataHandle hMatrixArray = data.inputArrayValue(aMatrix);
    MArrayDataHandle hInitMatrixArray = data.inputArrayValue(aInitMatrix);

    std::vector<unsigned int> activeIndices;
    getLogicalIndices(hMatrixArray, activeIndices);
    int curNumPrb = static_cast<int>(activeIndices.size());

    auto& gsPtr = geomStates[mIndex];
    if (!gsPtr) {
        gsPtr.reset(new GeomState());
    }
    GeomState& gs = *gsPtr;
    Laplacian& M = gs.M;
    BlendAff& B = gs.B;
    Distance& D = gs.D;
    auto& constraint = gs.constraint;
    auto& wr = gs.wr;
    auto& ws = gs.ws;
    auto& wl = gs.wl;
    auto& prevProbeIndices = gs.prevProbeIndices;
    MMatrix& prevLocalToWorld = gs.prevLocalToWorld;
    bool& hasPrevTransform = gs.hasPrevTransform;
    int& numPrb = gs.numPrb;
    int& numPts = gs.numPts;

    B.rotationConsistency = rotationConsistencyVal;
    B.modernMode = modern;

    if (curNumPrb == 0) {
        numPrb = 0;
        prevProbeIndices.clear();
        return MS::kSuccess;
    }

    // Read matrices matched by logical index (handles sparse arrays cleanly)
    std::vector<Matrix4d> initMatrix(curNumPrb), matrix(curNumPrb);
    for (int i = 0; i < curNumPrb; i++) {
        unsigned int idx = activeIndices[i];
        matrix[i] = readMatrixElementOrIdentity(hMatrixArray, idx);
        if (hInitMatrixArray.jumpToElement(idx) == MS::kSuccess) {
            initMatrix[i] = mmatrixToEigen(hInitMatrixArray.inputValue().asMatrix());
        } else {
            initMatrix[i] = matrix[i];
        }
    }

    // Get target vertex positions
    MPointArray Mpts;
    itGeo.allPositions(Mpts);
    MPointArray origLocalPts = Mpts;
    int new_numPts = static_cast<int>(Mpts.length());
    if (new_numPts == 0) {
        return MS::kSuccess;
    }
    const MMatrix worldToLocal = localToWorldMatrix.inverse();
    std::vector<Vector3d> pts(new_numPts);
    for (int j = 0; j < new_numPts; j++) {
        MPoint p = worldMode ? (Mpts[j] * localToWorldMatrix) : Mpts[j];
        pts[j] << p.x, p.y, p.z;
    }

    bool transformChanged = worldMode && (!hasPrevTransform || !(prevLocalToWorld == localToWorldMatrix));
    bool probesChanged = (activeIndices != prevProbeIndices) || (numPrb != curNumPrb) || (numPts != new_numPts);
    numPrb = curNumPrb;
    numPts = new_numPts;
    prevProbeIndices = activeIndices;
    prevLocalToWorld = localToWorldMatrix;
    hasPrevTransform = true;

    if (probesChanged) {
        B.clearRotation();
    }
    B.setNum(numPrb);
    for (int i = 0; i < numPrb; i++) {
        FullPivLU<Matrix4d> lu(initMatrix[i]);
        if (lu.isInvertible() && std::abs(initMatrix[i].determinant()) > 1e-12) {
            B.Aff[i] = lu.inverse() * matrix[i];
        } else {
            B.Aff[i] = Matrix4d::Identity();
        }
        B.centre[i] = modern ? transPart(initMatrix[i]) : Vector3d::Zero();
    }
    B.parametrise(blendMode);

    // Load per-vertex painted weights multiplied by envelope
    std::vector<double> ptsWeight(numPts, static_cast<double>(env));
    for (int i = 0; !itGeo.isDone(); itGeo.next()) {
        ptsWeight[i++] = static_cast<double>(env) * static_cast<double>(weightValue(data, mIndex, itGeo.index()));
    }

    if (gs.appliedWeightGen != weightGen || probesChanged || transformChanged) {
        std::vector<double> probeWeight(numPrb), probeRadius(numPrb);
        MArrayDataHandle hProbeWeight = data.inputArrayValue(aProbeWeight);
        for (int i = 0; i < numPrb; i++) {
            probeWeight[i] = std::max(0.0, readDoubleElementOrDefault(hProbeWeight, activeIndices[i], 1.0));
            probeRadius[i] = probeWeight[i] * effectRadius;
        }

        wr.resize(numPts);
        ws.resize(numPts);
        wl.resize(numPts);
        for (int j = 0; j < numPts; j++) {
            wr[j].assign(numPrb, 0.0);
            ws[j].assign(numPrb, 0.0);
            wl[j].assign(numPrb, 0.0);
        }
        D.setNum(numPrb, numPts, 0);
        D.computeDistPts(pts, B.centre);
        if (!modern) {
            std::vector<Vector3d> realCentres(numPrb);
            for (int i = 0; i < numPrb; ++i) realCentres[i] = transPart(initMatrix[i]);
            D.computeDistPts(pts, realCentres);
        }
        D.findClosestPts();

        std::vector<double> sigma;
        std::vector<Vector3d> hdlPts(numPrb);
        for (int i = 0; i < numPrb; ++i) hdlPts[i] = transPart(initMatrix[i]);
        Distance::computeSofteningRadii(pts, hdlPts, weightSmoothness, sigma);

        if (weightMode == WM_INV_DISTANCE) {
            for (int j = 0; j < numPts; j++) {
                for (int i = 0; i < numPrb; i++) {
                    double d = std::sqrt(D.distPts[i][j] * D.distPts[i][j] + sigma[i] * sigma[i]);
                    d = std::max(d, 1e-8);
                    const double numVal = modern ? probeWeight[i] : probeRadius[i];
                    wr[j][i] = ws[j][i] = wl[j][i] = numVal / std::pow(d, normExponent);
                }
            }
        } else if (weightMode == WM_CUTOFF_DISTANCE) {
            const double p_exp = std::max(normExponent, 0.1);
            for (int j = 0; j < numPts; j++) {
                for (int i = 0; i < numPrb; i++) {
                    if (probeRadius[i] <= 1e-12 || D.distPts[i][j] >= probeRadius[i]) {
                        wr[j][i] = ws[j][i] = wl[j][i] = 0.0;
                    } else {
                        double u = D.distPts[i][j] / probeRadius[i];
                        wr[j][i] = ws[j][i] = wl[j][i] = modern ? std::pow(1.0 - u * u, p_exp) : std::pow(1.0 - u, p_exp);
                    }
                }
            }
        } else if (weightMode == WM_GAUSSIAN) {
            const double g_exp = 2.0 * std::max(normExponent * 0.5, 0.1);
            for (int j = 0; j < numPts; j++) {
                for (int i = 0; i < numPrb; i++) {
                    if (probeRadius[i] <= 1e-12) {
                        wr[j][i] = ws[j][i] = wl[j][i] = 0.0;
                    } else {
                        double u = D.distPts[i][j] / probeRadius[i];
                        wr[j][i] = ws[j][i] = wl[j][i] = std::exp(-g_exp * u * u);
                    }
                }
            }
        } else if (weightMode == WM_DRAW) {
            MRampAttribute rWeightCurveR(thisNode, aWeightCurveR, &status);
            MRampAttribute rWeightCurveS(thisNode, aWeightCurveS, &status);
            MRampAttribute rWeightCurveL(thisNode, aWeightCurveL, &status);
            float val = 0.0f;
            for (int j = 0; j < numPts; j++) {
                for (int i = 0; i < numPrb; i++) {
                    if (probeRadius[i] <= 1e-12) {
                        wr[j][i] = ws[j][i] = wl[j][i] = 0.0;
                        continue;
                    }
                    float t = static_cast<float>(std::max(0.0, std::min(1.0, D.distPts[i][j] / probeRadius[i])));
                    rWeightCurveR.getValueAtPosition(t, val); wr[j][i] = val;
                    rWeightCurveS.getValueAtPosition(t, val); ws[j][i] = val;
                    rWeightCurveL.getValueAtPosition(t, val); wl[j][i] = val;
                }
            }
        } else if (weightMode & WM_HARMONIC) {
            int dim = makeFaceTet(data, input, inputGeom, mIndex, pts, M.tetList, M.tetMatrix, M.tetWeight);
            if (dim <= 0) return MS::kFailure;
            M.numTet = static_cast<int>(M.tetList.size() / 4);
            constraint.clear();
            bool useNbrBand = data.inputValue(aNeighbourWeighting).asBool();
            for (int i = 0; i < numPrb; i++) {
                const int cp = D.closestPts[i];
                if (cp < 0) continue;
                double d_min = D.distPts[i][cp];
                if (!modern) {
                    if (useNbrBand && probeRadius[i] > 1e-12) {
                        for (int j = 0; j < numPts; j++) {
                            if (D.distPts[i][j] <= probeRadius[i]) {
                                constraint.push_back(T(i, j, probeWeight[i]));
                            }
                        }
                    } else {
                        constraint.push_back(T(i, cp, probeWeight[i]));
                    }
                    continue;
                }
                double r_band = useNbrBand ? std::max(probeRadius[i], 1e-8) : std::max(sigma[i], 1e-8);
                double r_sq = r_band * r_band;
                std::vector<std::pair<int, double>> patch;
                double patchSum = 0.0;
                for (int j = 0; j < numPts; j++) {
                    double d = D.distPts[i][j];
                    double d2_ex = std::max(0.0, d * d - d_min * d_min);
                    if (d2_ex <= r_sq) {
                        double q = 1.0 - d2_ex / r_sq;
                        double w_pin = q * q;
                        if (w_pin > 1e-12) {
                            patch.push_back(std::make_pair(j, w_pin));
                            patchSum += w_pin;
                        }
                    }
                }
                if (patch.empty() || patchSum <= 1e-12) {
                    constraint.push_back(T(i, cp, probeWeight[i]));
                } else {
                    for (size_t k = 0; k < patch.size(); ++k) {
                        constraint.push_back(T(i, patch[k].first, probeWeight[i] * (patch[k].second / patchSum)));
                    }
                }
            }
            int numConstraint = static_cast<int>(constraint.size());
            M.constraintWeight.resize(numConstraint);
            M.constraintVal.resize(numConstraint, numPrb);
            M.constraintVal.setZero();
            for (int i = 0; i < numConstraint; i++) {
                M.constraintVal(i, constraint[i].row()) = 1.0;
                M.constraintWeight[i] = std::make_pair(constraint[i].col(), constraint[i].value());
            }
            if (!areaWeighted) {
                M.tetWeight.assign(M.numTet, 1.0);
            }
            int isError = 0;
            if (weightMode == WM_HARMONIC_ARAP) {
                M.computeTetMatrixInverse();
                M.dim = numPts + M.numTet;
                isError = M.ARAPprecompute();
            } else {
                M.dim = numPts;
                isError = M.cotanPrecompute(areaWeighted);
            }
            if (isError > 0) return MS::kFailure;
            M.harmonicSolve();
            for (int i = 0; i < numPrb; i++) {
                for (int j = 0; j < numPts; j++) {
                    wr[j][i] = ws[j][i] = wl[j][i] = std::max(0.0, M.Sol.coeff(j, i));
                }
            }
        }

        short normaliseWeightMode = data.inputValue(aNormaliseWeight).asShort();
        bool isBoundedLocal = modern && (weightMode == WM_CUTOFF_DISTANCE || weightMode == WM_GAUSSIAN || weightMode == WM_DRAW);
        const std::vector<double> ones(numPrb, 1.0);
        for (int j = 0; j < numPts; j++) {
            if (isBoundedLocal) {
                std::vector<double> nw;
                Distance::normaliseCoverage(normaliseWeightMode, wr[j], ones, ones, nw); wr[j] = nw;
                Distance::normaliseCoverage(normaliseWeightMode, ws[j], ones, ones, nw); ws[j] = nw;
                Distance::normaliseCoverage(normaliseWeightMode, wl[j], ones, ones, nw); wl[j] = nw;
            } else {
                D.normaliseWeight(normaliseWeightMode, wr[j]);
                D.normaliseWeight(normaliseWeightMode, ws[j]);
                D.normaliseWeight(normaliseWeightMode, wl[j]);
            }
        }
        gs.appliedWeightGen = weightGen;
    }

    if (weightMode == WM_HARMONIC_TRANS && blendMode == BM_SRL && static_cast<int>(B.logR.size()) == numPrb && static_cast<int>(B.logS.size()) == numPrb) {
        int numConstraint = static_cast<int>(constraint.size());
        M.constraintWeight.resize(numConstraint);
        M.constraintVal.resize(numConstraint, 12);
        M.constraintVal.setZero();
        for (int i = 0; i < numConstraint; i++) {
            int pIdx = constraint[i].row();
            M.constraintVal.row(i) << B.logR[pIdx](0, 1), B.logR[pIdx](0, 2), B.logR[pIdx](1, 2),
                B.logS[pIdx](0, 0), B.logS[pIdx](0, 1), B.logS[pIdx](0, 2),
                B.logS[pIdx](1, 1), B.logS[pIdx](1, 2), B.logS[pIdx](2, 2),
                B.L[pIdx](0), B.L[pIdx](1), B.L[pIdx](2);
            M.constraintWeight[i] = std::make_pair(constraint[i].col(), constraint[i].value());
        }
        M.harmonicSolve();
        for (int j = 0; j < numPts; j++) {
            Matrix3d RR, SS;
            RR << 0.0, M.Sol(j, 0), M.Sol(j, 1),
                 -M.Sol(j, 0), 0.0, M.Sol(j, 2),
                 -M.Sol(j, 1), -M.Sol(j, 2), 0.0;
            SS << M.Sol(j, 3), M.Sol(j, 4), M.Sol(j, 5),
                  M.Sol(j, 4), M.Sol(j, 6), M.Sol(j, 7),
                  M.Sol(j, 5), M.Sol(j, 7), M.Sol(j, 8);
            Vector3d l(M.Sol(j, 9), M.Sol(j, 10), M.Sol(j, 11));
            Matrix4d mat = pad(expSym(SS) * expSO(RR), l);
            RowVector4d p = pad(pts[j]) * mat;
            MPoint dp(p[0], p[1], p[2]);
            if (worldMode) dp *= worldToLocal;
            Mpts[j] = origLocalPts[j] + (dp - origLocalPts[j]) * ptsWeight[j];
        }
    } else {
#pragma omp parallel for
        for (int j = 0; j < numPts; j++) {
            Matrix4d mat = B.blend(blendMode, wr[j], ws[j], wl[j], frechetSum, ptsWeight[j]);
            RowVector4d p = pad(pts[j]) * mat;
            MPoint dp(p[0], p[1], p[2]);
            if (worldMode) dp *= worldToLocal;
            Mpts[j] = dp;
        }
    }

    itGeo.setAllPositions(Mpts);

    if (visualisationMode != VM_OFF && numPrb > 0) {
        std::vector<double> ptsColour(numPts, 0.0);
        if (visualisationMode == VM_STIFFNESS) {
            for (int i = 0; i < numPts; i++) {
                ptsColour[i] = 1.0 - ptsWeight[i];
            }
        } else if (visualisationMode == VM_EFFECT) {
            for (int j = 0; j < numPts; j++) {
                ptsColour[j] = visualisationMultiplier * wr[j][numPrb - 1];
            }
        }
        visualise(data, outputGeom, ptsColour, mIndex);
    }

    return MS::kSuccess;
}

MStatus probeDeformerNode::initialize() {
    MFnNumericAttribute nAttr;
    MFnEnumAttribute eAttr;
    MFnMatrixAttribute mAttr;
    MRampAttribute rAttr;

    aComputeWeight = nAttr.create("computeWeight", "computeWeight", MFnNumericData::kBoolean, true);
    nAttr.setHidden(true);
    nAttr.setStorable(false);
    nAttr.setKeyable(false);
    addAttribute(aComputeWeight);

    aMatrix = mAttr.create("probeMatrix", "pm");
    mAttr.setStorable(false);
    mAttr.setHidden(true);
    mAttr.setArray(true);
    mAttr.setUsesArrayDataBuilder(true);
    mAttr.setDisconnectBehavior(MFnAttribute::kDelete);
    addAttribute(aMatrix);
    attributeAffects(aMatrix, outputGeom);

    aInitMatrix = mAttr.create("initProbeMatrix", "ipm");
    mAttr.setHidden(true);
    mAttr.setArray(true);
    mAttr.setStorable(true);
    mAttr.setUsesArrayDataBuilder(true);
    addAttribute(aInitMatrix);
    attributeAffects(aInitMatrix, outputGeom);
    attributeAffects(aInitMatrix, aComputeWeight);

    aBlendMode = eAttr.create("blendMode", "bm", BM_SSE);
    eAttr.addField("expSO+expSym", BM_SRL);
    eAttr.addField("expSE+expSym", BM_SSE);
    eAttr.addField("logmatrix3", BM_LOG3);
    eAttr.addField("logmatrix4", BM_LOG4);
    eAttr.addField("quat+linear", BM_SQL);
    eAttr.addField("linear", BM_AFF);
    eAttr.addField("off", BM_OFF);
    eAttr.setStorable(true);
    addAttribute(aBlendMode);
    attributeAffects(aBlendMode, outputGeom);

    aRotationConsistency = nAttr.create("rotationConsistency", "rc", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aRotationConsistency);
    attributeAffects(aRotationConsistency, outputGeom);

    aFrechetSum = nAttr.create("frechetSum", "fs", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aFrechetSum);
    attributeAffects(aFrechetSum, outputGeom);

    aWorldMode = nAttr.create("worldMode", "wrldmd", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aWorldMode);
    attributeAffects(aWorldMode, outputGeom);
    attributeAffects(aWorldMode, aComputeWeight);

    aNeighbourWeighting = nAttr.create("neighbourWeighting", "nghbrw", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aNeighbourWeighting);
    attributeAffects(aNeighbourWeighting, outputGeom);
    attributeAffects(aNeighbourWeighting, aComputeWeight);

    aNormaliseWeight = eAttr.create("normaliseWeight", "nw", NM_LINEAR);
    eAttr.addField("NONE", NM_NONE);
    eAttr.addField("Linear", NM_LINEAR);
    eAttr.addField("Softmax", NM_SOFTMAX);
    eAttr.setStorable(true);
    addAttribute(aNormaliseWeight);
    attributeAffects(aNormaliseWeight, outputGeom);
    attributeAffects(aNormaliseWeight, aComputeWeight);

    aWeightMode = eAttr.create("weightMode", "wtm", WM_INV_DISTANCE);
    eAttr.addField("inverse", WM_INV_DISTANCE);
    eAttr.addField("cutoff", WM_CUTOFF_DISTANCE);
    eAttr.addField("draw", WM_DRAW);
    eAttr.addField("gaussian", WM_GAUSSIAN);
    eAttr.addField("harmonic-cotan", WM_HARMONIC_COTAN);
    eAttr.setStorable(true);
    addAttribute(aWeightMode);
    attributeAffects(aWeightMode, outputGeom);
    attributeAffects(aWeightMode, aComputeWeight);

    aAreaWeighted = nAttr.create("areaWeighted", "aw", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aAreaWeighted);
    attributeAffects(aAreaWeighted, outputGeom);
    attributeAffects(aAreaWeighted, aComputeWeight);

    aEffectRadius = nAttr.create("effectRadius", "er", MFnNumericData::kDouble, 8.0);
    nAttr.setMin(1e-6);
    nAttr.setStorable(true);
    addAttribute(aEffectRadius);
    attributeAffects(aEffectRadius, outputGeom);
    attributeAffects(aEffectRadius, aComputeWeight);

    aNormExponent = nAttr.create("normExponent", "ne", MFnNumericData::kDouble, 2.0);
    nAttr.setStorable(true);
    addAttribute(aNormExponent);
    attributeAffects(aNormExponent, outputGeom);
    attributeAffects(aNormExponent, aComputeWeight);

    aWeightSmoothness = nAttr.create("weightSmoothness", "wsm", MFnNumericData::kDouble, 0.35);
    nAttr.setMin(0.0);
    nAttr.setMax(5.0);
    nAttr.setKeyable(true);
    nAttr.setStorable(true);
    addAttribute(aWeightSmoothness);
    attributeAffects(aWeightSmoothness, outputGeom);
    attributeAffects(aWeightSmoothness, aComputeWeight);

    aAlgorithmVersion = nAttr.create("algorithmVersion", "algv", MFnNumericData::kShort, 1);
    nAttr.setMin(0);
    nAttr.setMax(1);
    nAttr.setStorable(true);
    nAttr.setKeyable(false);
    addAttribute(aAlgorithmVersion);
    attributeAffects(aAlgorithmVersion, outputGeom);
    attributeAffects(aAlgorithmVersion, aComputeWeight);

    aProbeWeight = nAttr.create("probeWeight", "prw", MFnNumericData::kDouble, 1.0);
    nAttr.setArray(true);
    nAttr.setStorable(true);
    nAttr.setUsesArrayDataBuilder(true);
    addAttribute(aProbeWeight);
    attributeAffects(aProbeWeight, outputGeom);
    attributeAffects(aProbeWeight, aComputeWeight);

    aVisualisationMode = eAttr.create("visualisationMode", "vm", VM_OFF);
    eAttr.addField("off", VM_OFF);
    eAttr.addField("effect", VM_EFFECT);
    eAttr.addField("stiffness", VM_STIFFNESS);
    eAttr.setStorable(true);
    addAttribute(aVisualisationMode);
    attributeAffects(aVisualisationMode, outputGeom);

    aVisualisationMultiplier = nAttr.create("visualisationMultiplier", "vmp", MFnNumericData::kDouble, 1.0);
    nAttr.setStorable(true);
    addAttribute(aVisualisationMultiplier);
    attributeAffects(aVisualisationMultiplier, outputGeom);

    aWeightCurveR = rAttr.createCurveRamp("weightCurveRotation", "wcr");
    addAttribute(aWeightCurveR);
    attributeAffects(aWeightCurveR, outputGeom);
    attributeAffects(aWeightCurveR, aComputeWeight);

    aWeightCurveS = rAttr.createCurveRamp("weightCurveShear", "wcs");
    addAttribute(aWeightCurveS);
    attributeAffects(aWeightCurveS, outputGeom);
    attributeAffects(aWeightCurveS, aComputeWeight);

    aWeightCurveL = rAttr.createCurveRamp("weightCurveTranslation", "wcl");
    addAttribute(aWeightCurveL);
    attributeAffects(aWeightCurveL, outputGeom);
    attributeAffects(aWeightCurveL, aComputeWeight);

    return MS::kSuccess;
}

MStatus probeDeformerNode::accessoryNodeSetup(MDagModifier& /*cmd*/) {
    MStatus stat;
    MObject thisNode = thisMObject();
    MRampAttribute rWeightCurveR(thisNode, probeDeformerNode::aWeightCurveR, &stat);
    MRampAttribute rWeightCurveS(thisNode, probeDeformerNode::aWeightCurveS, &stat);
    MRampAttribute rWeightCurveL(thisNode, probeDeformerNode::aWeightCurveL, &stat);

    MFloatArray a1, b1;
    MIntArray c1;
    a1.append(0.0f); a1.append(1.0f);
    b1.append(1.0f); b1.append(0.0f);
    c1.append(MRampAttribute::kSmooth); c1.append(MRampAttribute::kSmooth);

    rWeightCurveR.addEntries(a1, b1, c1);
    rWeightCurveS.addEntries(a1, b1, c1);
    rWeightCurveL.addEntries(a1, b1, c1);
    return stat;
}

void probeDeformerNode::postConstructor() {
    setDeformationDetails(kDeformsColors);
}

MStatus initializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj, "Shizuo KAJI", "0.3", "Any");
    status = plugin.registerNode(probeDeformerNode::nodeName, probeDeformerNode::id,
                                 probeDeformerNode::creator, probeDeformerNode::initialize,
                                 MPxNode::kDeformerNode);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    MGlobal::executeCommand("makePaintable -attrType multiFloat -sm deformer probeDeformer weights;");
    return status;
}

MStatus uninitializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj);
    status = plugin.deregisterNode(probeDeformerNode::id);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    MGlobal::executeCommand("makePaintable -attrType multiFloat -sm deformer probeDeformer weights;");
    return status;
}
