/**
 * @file probeDeformerARAP.cpp
 * @brief Probe Deformer ARAP plugin for Maya
 * @section LICENSE The MIT License
 * @section requirements: Eigen 3, Maya SDK, AffineLib
 * @version 0.30
 * @date 2026
 * @author Shizuo KAJI
 */

#include "mayaHeaders.h"
#include "probeDeformerARAP.h"

#include <algorithm>
#include <cmath>
#include <set>

using namespace Eigen;
using namespace AffineLib;
using namespace Tetrise;

MTypeId probeDeformerARAPNode::id(0x00000104);
MString probeDeformerARAPNode::nodeName("probeDeformerARAP");
MObject probeDeformerARAPNode::aARAP;
MObject probeDeformerARAPNode::aMatrix;
MObject probeDeformerARAPNode::aInitMatrix;
MObject probeDeformerARAPNode::aWorldMode;
MObject probeDeformerARAPNode::aBlendMode;
MObject probeDeformerARAPNode::aTetMode;
MObject probeDeformerARAPNode::aWeightMode;
MObject probeDeformerARAPNode::aWeightCurveR;
MObject probeDeformerARAPNode::aWeightCurveS;
MObject probeDeformerARAPNode::aWeightCurveL;
MObject probeDeformerARAPNode::aEffectRadius;
MObject probeDeformerARAPNode::aTransWeight;
MObject probeDeformerARAPNode::aConstraintWeight;
MObject probeDeformerARAPNode::aRotationConsistency;
MObject probeDeformerARAPNode::aFrechetSum;
MObject probeDeformerARAPNode::aNormExponent;
MObject probeDeformerARAPNode::aIteration;
MObject probeDeformerARAPNode::aConstraintRadius;
MObject probeDeformerARAPNode::aConstraintMode;
MObject probeDeformerARAPNode::aVisualisationMultiplier;
MObject probeDeformerARAPNode::aVisualisationMode;
MObject probeDeformerARAPNode::aSupervisedMesh;
MObject probeDeformerARAPNode::aStiffness;
MObject probeDeformerARAPNode::aProbeWeight;
MObject probeDeformerARAPNode::aProbeConstraintRadius;
MObject probeDeformerARAPNode::aComputeWeight;
MObject probeDeformerARAPNode::aNormaliseWeight;
MObject probeDeformerARAPNode::aAreaWeighted;
MObject probeDeformerARAPNode::aNeighbourWeighting;
MObject probeDeformerARAPNode::aWeightSmoothness;
MObject probeDeformerARAPNode::aAlgorithmVersion;

void* probeDeformerARAPNode::creator() { return new probeDeformerARAPNode; }

MStatus probeDeformerARAPNode::deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex) {
    MObject thisNode = thisMObject();
    MStatus status;
    syncMayaOpenMPThreads();

    float env = data.inputValue(envelope).asFloat();
    if (env <= 0.0f) {
        return MS::kSuccess;
    }

    bool worldMode = data.inputValue(aWorldMode).asBool();
    bool areaWeighted = data.inputValue(aAreaWeighted).asBool();
    short stiffnessMode = data.inputValue(aStiffness).asShort();
    short blendMode = data.inputValue(aBlendMode).asShort();
    short tetMode = data.inputValue(aTetMode).asShort();
    short numIter = std::max<short>(1, data.inputValue(aIteration).asShort());
    short constraintMode = data.inputValue(aConstraintMode).asShort();
    short visualisationMode = data.inputValue(aVisualisationMode).asShort();
    double transWeightVal = data.inputValue(aTransWeight).asDouble();
    double constraintWeight = data.inputValue(aConstraintWeight).asDouble();
    double normExponent = data.inputValue(aNormExponent).asDouble();
    double weightSmoothness = std::max(0.0, data.inputValue(aWeightSmoothness).asDouble());
    short algorithmVersion = data.inputValue(aAlgorithmVersion).asShort();
    const bool modern = (algorithmVersion >= 1);
    double visualisationMultiplier = data.inputValue(aVisualisationMultiplier).asDouble();

    if (blendMode == BM_OFF) {
        return MS::kSuccess;
    }

    MArrayDataHandle hMatrixArray = data.inputArrayValue(aMatrix);
    MArrayDataHandle hInitMatrixArray = data.inputArrayValue(aInitMatrix);

    std::vector<unsigned int> activeIndices;
    getLogicalIndices(hMatrixArray, activeIndices);
    int curNumPrb = static_cast<int>(activeIndices.size());
    if (curNumPrb == 0) {
        auto it = geomStates.find(mIndex);
        if (it != geomStates.end() && it->second) {
            it->second->numPrb = 0;
            it->second->prevProbeIndices.clear();
        }
        return MS::kSuccess;
    }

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

    MPointArray Mpts;
    itGeo.allPositions(Mpts);
    MPointArray origLocalPts = Mpts;
    int numPts = static_cast<int>(Mpts.length());
    if (numPts == 0) {
        return MS::kSuccess;
    }
    const MMatrix worldToLocal = localToWorldMatrix.inverse();

    if (!data.isClean(aARAP)) {
        ++arapGen;
        data.setClean(aARAP);
    }
    if (!data.isClean(aComputeWeight)) {
        ++weightGen;
        data.setClean(aComputeWeight);
    }

    auto& gsPtr = geomStates[mIndex];
    if (!gsPtr) {
        gsPtr.reset(new GeomState());
    }
    GeomState& gs = *gsPtr;
    BlendAff& B = gs.B;
    Distance& D = gs.D;
    Laplacian& mesh = gs.mesh;
    mesh.transWeight = transWeightVal;
    auto& tetCenter = gs.tetCenter;
    auto& vertexList = gs.vertexList;
    auto& edgeList = gs.edgeList;
    auto& faceList = gs.faceList;
    auto& pts = gs.pts;
    auto& new_pts = gs.new_pts;
    auto& wr = gs.wr;
    auto& ws = gs.ws;
    auto& wl = gs.wl;
    auto& prevProbeIndices = gs.prevProbeIndices;
    MMatrix& prevLocalToWorld = gs.prevLocalToWorld;
    bool& hasPrevTransform = gs.hasPrevTransform;
    short& isError = gs.isError;
    int& numPrb = gs.numPrb;
    auto& constraint = gs.constraint;
    auto& A = gs.A;
    auto& Q = gs.Q;
    auto& blendedSE = gs.blendedSE;
    auto& blendedR = gs.blendedR;
    auto& blendedS = gs.blendedS;
    auto& tetEnergy = gs.tetEnergy;

    bool transformChanged = worldMode && (!hasPrevTransform || !(prevLocalToWorld == localToWorldMatrix));
    bool probesChanged = (activeIndices != prevProbeIndices) || (numPrb != curNumPrb) || (static_cast<int>(pts.size()) != numPts);
    numPrb = curNumPrb;
    prevProbeIndices = activeIndices;
    prevLocalToWorld = localToWorldMatrix;
    hasPrevTransform = true;
    if (probesChanged) {
        B.clearRotation();
    }
    B.setNum(numPrb);

    bool needARAP = (gs.appliedArapGen != arapGen) || probesChanged || transformChanged;
    if (needARAP) {
        isError = 0;
        pts.resize(numPts);
        for (int j = 0; j < numPts; j++) {
            MPoint p = worldMode ? (Mpts[j] * localToWorldMatrix) : Mpts[j];
            pts[j] << p.x, p.y, p.z;
        }
        int dim = getMeshData(data, input, inputGeom, mIndex, tetMode, pts, mesh.tetList, faceList, edgeList, vertexList, mesh.tetMatrix, mesh.tetWeight);
        if (dim <= 0) {
            isError = ERROR_ARAP_PRECOMPUTE;
            return MS::kFailure;
        }
        mesh.dim = removeDegenerate(tetMode, numPts, mesh.tetList, faceList, edgeList, vertexList, mesh.tetMatrix);
        makeTetMatrix(tetMode, pts, mesh.tetList, faceList, edgeList, vertexList, mesh.tetMatrix, mesh.tetWeight);
        makeTetCenterList(tetMode, pts, mesh.tetList, tetCenter);
        mesh.numTet = static_cast<int>(mesh.tetList.size() / 4);
        mesh.computeTetMatrixInverse();
        if (mesh.numTet == 0) {
            isError = ERROR_ARAP_PRECOMPUTE;
            return MS::kFailure;
        }
        std::vector<Vector3d> hdlPts(numPrb);
        for (int i = 0; i < numPrb; i++) {
            hdlPts[i] = transPart(initMatrix[i]);
            B.centre[i] = modern ? hdlPts[i] : Vector3d::Zero();
        }
        D.setNum(numPrb, numPts, mesh.numTet);
        D.computeDistTet(tetCenter, hdlPts);
        D.findClosestTet();
        D.computeDistPts(pts, hdlPts);
        D.findClosestPts();
        if (!areaWeighted) {
            mesh.tetWeight.assign(mesh.numTet, 1.0);
        }
    }

    if (needARAP) {
        if (stiffnessMode == SM_PAINT) {
            VectorXd ptsWeight(numPts);
            for (int i = 0; !itGeo.isDone(); itGeo.next()) {
                double wv = static_cast<double>(weightValue(data, mIndex, itGeo.index()));
                ptsWeight[i++] = (wv > 1e-6) ? wv : 1e-6;
            }
            makeTetWeightList(tetMode, mesh.tetList, faceList, edgeList, vertexList, ptsWeight, mesh.tetWeight);
        } else if (stiffnessMode == SM_LEARN) {
            std::vector<double> learnEnergy(mesh.numTet, 0.0);
            MArrayDataHandle hSupervisedMesh = data.inputArrayValue(aSupervisedMesh);
            unsigned int numSupervisedMesh = hSupervisedMesh.elementCount();
            for (unsigned int j = 0; j < numSupervisedMesh; j++) {
                hSupervisedMesh.jumpToArrayElement(j);
                MObject sObj = hSupervisedMesh.inputValue().asMesh();
                if (sObj.isNull()) continue;
                MFnMesh ex_mesh(sObj);
                MPointArray Mspts;
                ex_mesh.getPoints(Mspts);
                if (numPts != static_cast<int>(Mspts.length())) {
                    MGlobal::displayWarning("probeDeformerARAP: incompatible supervised mesh vertex count.");
                    continue;
                }
                std::vector<Vector3d> spts(numPts);
                for (int i = 0; i < numPts; i++) {
                    spts[i] << Mspts[i].x, Mspts[i].y, Mspts[i].z;
                }
                std::vector<double> dummy_weight;
                makeTetMatrix(tetMode, spts, mesh.tetList, faceList, edgeList, vertexList, Q, dummy_weight);
                Matrix3d S, R;
                for (int i = 0; i < mesh.numTet; i++) {
                    polarHigham((mesh.tetMatrixInverse[i] * Q[i]).block<3, 3>(0, 0), S, R);
                    learnEnergy[i] += (S - Matrix3d::Identity()).squaredNorm();
                }
            }
            double max_energy = *std::max_element(learnEnergy.begin(), learnEnergy.end());
            for (int i = 0; i < mesh.numTet; i++) {
                double wv = 1.0 - learnEnergy[i] / (max_energy + 1e-12);
                mesh.tetWeight[i] *= wv * wv;
            }
        }

        constraint.clear();
        if (constraintMode == CONSTRAINT_NEIGHBOUR) {
            MArrayDataHandle hPCR = data.inputArrayValue(aProbeConstraintRadius);
            double constraintRadius = std::max(data.inputValue(aConstraintRadius).asDouble(), 1e-8);
            for (int i = 0; i < numPrb; i++) {
                const int cp = D.closestPts[i];
                const int ct = D.closestTet[i];
                if (cp < 0 && ct < 0) continue;
                double pcr = std::max(0.0, readDoubleElementOrDefault(hPCR, activeIndices[i], 1.0));
                double r = constraintRadius * pcr;
                if (!modern) {
                    bool any = false;
                    for (int j = 0; j < numPts; j++) {
                        if (r > 1e-12 && D.distPts[i][j] <= r) {
                            double wv = constraintWeight * std::pow(1.0 - D.distPts[i][j] / r, normExponent);
                            constraint.push_back(T(i, j, wv));
                            any = true;
                        }
                    }
                    if (!any && ct >= 0) {
                        constraint.push_back(T(i, mesh.tetList[4 * ct], constraintWeight));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 1], constraintWeight));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 2], constraintWeight));
                    }
                    continue;
                }
                double d_min = (cp >= 0) ? D.distPts[i][cp] : HUGE_VAL;
                std::vector<std::pair<int, double>> patch;
                double patchSum = 0.0;
                if (std::isfinite(d_min) && r > 1e-12) {
                    double r_sq = r * r;
                    for (int j = 0; j < numPts; j++) {
                        double d = D.distPts[i][j];
                        double d2_ex = std::max(0.0, d * d - d_min * d_min);
                        if (d2_ex <= r_sq) {
                            double q = 1.0 - d2_ex / r_sq;
                            double phi = q * q;
                            if (phi > 1e-12) {
                                patch.push_back(std::make_pair(j, phi));
                                patchSum += phi;
                            }
                        }
                    }
                }
                if (patch.empty() || patchSum <= 1e-12) {
                    if (ct >= 0) {
                        constraint.push_back(T(i, mesh.tetList[4 * ct], constraintWeight / 3.0));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 1], constraintWeight / 3.0));
                        constraint.push_back(T(i, mesh.tetList[4 * ct + 2], constraintWeight / 3.0));
                    }
                } else {
                    for (size_t k = 0; k < patch.size(); ++k) {
                        constraint.push_back(T(i, patch[k].first, constraintWeight * (patch[k].second / patchSum)));
                    }
                }
            }
        } else {
            for (int i = 0; i < numPrb; i++) {
                int ct = D.closestTet[i];
                if (ct < 0) continue;
                const double cw_face = modern ? (constraintWeight / 3.0) : constraintWeight;
                constraint.push_back(T(i, mesh.tetList[4 * ct], cw_face));
                constraint.push_back(T(i, mesh.tetList[4 * ct + 1], cw_face));
                constraint.push_back(T(i, mesh.tetList[4 * ct + 2], cw_face));
            }
        }
        int numConstraint = static_cast<int>(constraint.size());
        mesh.constraintWeight.resize(numConstraint);
        mesh.constraintVal.resize(numConstraint, numPrb);
        for (int cur = 0; cur < numConstraint; cur++) {
            mesh.constraintWeight[cur] = std::make_pair(constraint[cur].col(), constraint[cur].value());
        }
        isError = static_cast<short>(mesh.ARAPprecompute());
        if (isError == 0) {
            gs.appliedArapGen = arapGen;
        }
    }

    if (isError > 0) {
        return MS::kFailure;
    }

    if (gs.appliedWeightGen != weightGen || probesChanged || transformChanged || needARAP) {
        std::vector<Vector3d> hdlPts(numPrb);
        for (int i = 0; i < numPrb; ++i) hdlPts[i] = transPart(initMatrix[i]);
        MArrayDataHandle hPW = data.inputArrayValue(aProbeWeight);
        double effectRadius = std::max(data.inputValue(aEffectRadius).asDouble(), 1e-8);
        std::vector<double> probeWeight(numPrb), probeRadius(numPrb);
        for (int i = 0; i < numPrb; i++) {
            probeWeight[i] = std::max(0.0, readDoubleElementOrDefault(hPW, activeIndices[i], 1.0));
            probeRadius[i] = probeWeight[i] * effectRadius;
        }
        wr.resize(mesh.numTet);
        ws.resize(mesh.numTet);
        wl.resize(mesh.numTet);
        for (int j = 0; j < mesh.numTet; j++) {
            wr[j].assign(numPrb, 0.0);
            ws[j].assign(numPrb, 0.0);
            wl[j].assign(numPrb, 0.0);
        }
        std::vector<double> sigmaTet, sigmaPts;
        Distance::computeSofteningRadii(tetCenter, hdlPts, weightSmoothness, sigmaTet);
        Distance::computeSofteningRadii(pts, hdlPts, weightSmoothness, sigmaPts);
        short weightMode = data.inputValue(aWeightMode).asShort();
        if (weightMode == WM_INV_DISTANCE) {
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numPrb; i++) {
                    double d = std::sqrt(D.distTet[i][j] * D.distTet[i][j] + sigmaTet[i] * sigmaTet[i]);
                    d = std::max(d, 1e-8);
                    const double numVal = modern ? probeWeight[i] : probeRadius[i];
                    wr[j][i] = ws[j][i] = wl[j][i] = numVal / std::pow(d, normExponent);
                }
            }
        } else if (weightMode == WM_CUTOFF_DISTANCE) {
            const double p_exp = std::max(normExponent, 0.1);
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numPrb; i++) {
                    if (probeRadius[i] <= 1e-12 || D.distTet[i][j] >= probeRadius[i]) {
                        wr[j][i] = ws[j][i] = wl[j][i] = 0.0;
                    } else {
                        double u = D.distTet[i][j] / probeRadius[i];
                        wr[j][i] = ws[j][i] = wl[j][i] = modern ? std::pow(1.0 - u * u, p_exp) : std::pow(1.0 - u, p_exp);
                    }
                }
            }
        } else if (weightMode == WM_GAUSSIAN) {
            const double g_exp = 2.0 * std::max(normExponent * 0.5, 0.1);
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numPrb; i++) {
                    if (probeRadius[i] <= 1e-12) {
                        wr[j][i] = ws[j][i] = wl[j][i] = 0.0;
                    } else {
                        double u = D.distTet[i][j] / probeRadius[i];
                        wr[j][i] = ws[j][i] = wl[j][i] = std::exp(-g_exp * u * u);
                    }
                }
            }
        } else if (weightMode == WM_DRAW) {
            float val = 0.0f;
            MRampAttribute rWeightCurveR(thisNode, aWeightCurveR, &status);
            MRampAttribute rWeightCurveS(thisNode, aWeightCurveS, &status);
            MRampAttribute rWeightCurveL(thisNode, aWeightCurveL, &status);
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numPrb; i++) {
                    if (probeRadius[i] <= 1e-12) {
                        wr[j][i] = ws[j][i] = wl[j][i] = 0.0;
                        continue;
                    }
                    float t = static_cast<float>(std::max(0.0, std::min(1.0, D.distTet[i][j] / probeRadius[i])));
                    rWeightCurveR.getValueAtPosition(t, val); wr[j][i] = val;
                    rWeightCurveS.getValueAtPosition(t, val); ws[j][i] = val;
                    rWeightCurveL.getValueAtPosition(t, val); wl[j][i] = val;
                }
            }
        } else if (weightMode & WM_HARMONIC) {
            Laplacian harmonicWeighting;
            int hdim = makeFaceTet(data, input, inputGeom, mIndex, pts, harmonicWeighting.tetList, harmonicWeighting.tetMatrix, harmonicWeighting.tetWeight);
            if (hdim <= 0) return MS::kFailure;
            harmonicWeighting.numTet = static_cast<int>(harmonicWeighting.tetList.size() / 4);
            std::vector<T> weightConstraint;
            bool useNbrBand = data.inputValue(aNeighbourWeighting).asBool();
            for (int i = 0; i < numPrb; i++) {
                const int cp = D.closestPts[i];
                if (cp < 0) continue;
                double d_min = D.distPts[i][cp];
                if (!modern) {
                    if (useNbrBand && probeRadius[i] > 1e-12) {
                        for (int j = 0; j < numPts; j++) {
                            if (D.distPts[i][j] <= probeRadius[i]) {
                                weightConstraint.push_back(T(i, j, probeWeight[i]));
                            }
                        }
                    } else {
                        weightConstraint.push_back(T(i, cp, probeWeight[i]));
                    }
                    continue;
                }
                double r_band = useNbrBand ? std::max(probeRadius[i], 1e-8) : std::max(sigmaPts[i], 1e-8);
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
                    weightConstraint.push_back(T(i, cp, probeWeight[i]));
                } else {
                    for (size_t k = 0; k < patch.size(); ++k) {
                        weightConstraint.push_back(T(i, patch[k].first, probeWeight[i] * (patch[k].second / patchSum)));
                    }
                }
            }
            int numWC = static_cast<int>(weightConstraint.size());
            harmonicWeighting.constraintWeight.resize(numWC);
            harmonicWeighting.constraintVal.resize(numWC, numPrb);
            harmonicWeighting.constraintVal.setZero();
            for (int i = 0; i < numWC; i++) {
                harmonicWeighting.constraintVal(i, weightConstraint[i].row()) = 1.0;
                harmonicWeighting.constraintWeight[i] = std::make_pair(weightConstraint[i].col(), weightConstraint[i].value());
            }
            if (!areaWeighted) {
                harmonicWeighting.tetWeight.assign(harmonicWeighting.numTet, 1.0);
            }
            int wErr = 0;
            if (weightMode == WM_HARMONIC_ARAP) {
                harmonicWeighting.computeTetMatrixInverse();
                harmonicWeighting.dim = numPts + harmonicWeighting.numTet;
                wErr = harmonicWeighting.ARAPprecompute();
            } else {
                harmonicWeighting.dim = numPts;
                wErr = harmonicWeighting.cotanPrecompute(areaWeighted);
            }
            if (wErr > 0) return MS::kFailure;
            std::vector<std::vector<double>> w_tet(numPrb);
            harmonicWeighting.harmonicSolve();
            for (int i = 0; i < numPrb; i++) {
                makeTetWeightList(tetMode, mesh.tetList, faceList, edgeList, vertexList, harmonicWeighting.Sol.col(i), w_tet[i]);
                for (int j = 0; j < mesh.numTet; j++) {
                    wr[j][i] = ws[j][i] = wl[j][i] = std::max(0.0, w_tet[i][j]);
                }
            }
        }
        short normaliseWeightMode = data.inputValue(aNormaliseWeight).asShort();
        bool isBoundedLocal = modern && (weightMode == WM_CUTOFF_DISTANCE || weightMode == WM_GAUSSIAN || weightMode == WM_DRAW);
        const std::vector<double> ones(numPrb, 1.0);
        for (int j = 0; j < mesh.numTet; j++) {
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

    B.rotationConsistency = data.inputValue(aRotationConsistency).asBool();
    B.modernMode = modern;
    bool frechetSum = data.inputValue(aFrechetSum).asBool();
    blendedSE.resize(mesh.numTet);
    blendedR.resize(mesh.numTet);
    blendedS.resize(mesh.numTet);
    A.resize(mesh.numTet);
    for (int i = 0; i < numPrb; i++) {
        B.centre[i] = modern ? transPart(initMatrix[i]) : Vector3d::Zero();
        FullPivLU<Matrix4d> lu(initMatrix[i]);
        if (lu.isInvertible() && std::abs(initMatrix[i].determinant()) > 1e-12) {
            B.Aff[i] = lu.inverse() * matrix[i];
        } else {
            B.Aff[i] = Matrix4d::Identity();
        }
    }
    B.parametrise(blendMode);

#pragma omp parallel for
    for (int j = 0; j < mesh.numTet; j++) {
        A[j] = B.blend(blendMode, wr[j], ws[j], wl[j], frechetSum, 1.0, &blendedS[j]);
    }

    tetEnergy.assign(mesh.numTet, 0.0);

    int numConstraints = static_cast<int>(constraint.size());
    mesh.constraintVal.resize(numConstraints, 3);
    for (int cur = 0; cur < numConstraints; cur++) {
        RowVector4d cv = pad(pts[constraint[cur].col()]) * B.Aff[constraint[cur].row()];
        mesh.constraintVal(cur, 0) = cv[0];
        mesh.constraintVal(cur, 1) = cv[1];
        mesh.constraintVal(cur, 2) = cv[2];
    }

    for (int k = 0; k < numIter; k++) {
        mesh.ARAPSolve(A);
        new_pts.resize(numPts);
        for (int i = 0; i < numPts; i++) {
            new_pts[i] << mesh.Sol(i, 0), mesh.Sol(i, 1), mesh.Sol(i, 2);
        }
        if (k + 1 < numIter || visualisationMode == VM_ENERGY) {
            std::vector<double> dummy_weight;
            makeTetMatrix(tetMode, new_pts, mesh.tetList, faceList, edgeList, vertexList, Q, dummy_weight);
            if (blendMode == BM_AFF || blendMode == BM_LOG4 || blendMode == BM_LOG3) {
#pragma omp parallel for
                for (int i = 0; i < mesh.numTet; i++) {
                    polarHigham(A[i].block<3, 3>(0, 0), blendedS[i], blendedR[i]);
                }
            }
#pragma omp parallel for
            for (int i = 0; i < mesh.numTet; i++) {
                Matrix3d newS, newR;
                polarHigham((mesh.tetMatrixInverse[i] * Q[i]).block<3, 3>(0, 0), newS, newR);
                tetEnergy[i] = (newS - blendedS[i]).squaredNorm();
                const Matrix3d Mold = A[i].block<3, 3>(0, 0);
                const Matrix3d Mnew = blendedS[i] * newR;
                if (modern && i < static_cast<int>(tetCenter.size())) {
                    A[i].block<1, 3>(3, 0) += tetCenter[i].transpose() * (Mold - Mnew);
                }
                A[i].block<3, 3>(0, 0) = Mnew;
            }
        }
    }

    for (int i = 0; i < numPts; i++) {
        MPoint dp(mesh.Sol(i, 0), mesh.Sol(i, 1), mesh.Sol(i, 2));
        if (worldMode) dp *= worldToLocal;
        Mpts[i] = origLocalPts[i] + (dp - origLocalPts[i]) * static_cast<double>(env);
    }
    itGeo.setAllPositions(Mpts);

    if (visualisationMode != VM_OFF) {
        std::vector<double> ptsColour(numPts, 0.0);
        if (visualisationMode == VM_ENERGY) {
            makePtsWeightList(tetMode, numPts, mesh.tetList, faceList, edgeList, vertexList, tetEnergy, ptsColour);
            for (int i = 0; i < numPts; i++) {
                ptsColour[i] *= visualisationMultiplier;
            }
        } else if (visualisationMode == VM_STIFFNESS) {
            makePtsWeightList(tetMode, numPts, mesh.tetList, faceList, edgeList, vertexList, mesh.tetWeight, ptsColour);
            double maxval = ptsColour.empty() ? 0.0 : *std::max_element(ptsColour.begin(), ptsColour.end());
            if (maxval > 1e-12) {
                for (int i = 0; i < numPts; i++) {
                    ptsColour[i] = 1.0 - ptsColour[i] / maxval;
                }
            }
        } else if (visualisationMode == VM_CONSTRAINT) {
            for (size_t i = 0; i < constraint.size(); i++) {
                ptsColour[constraint[i].col()] += constraint[i].value();
            }
        } else if (visualisationMode == VM_EFFECT && numPrb > 0) {
            std::vector<double> wsum(mesh.numTet, 0.0);
            for (int j = 0; j < mesh.numTet; j++) {
                wsum[j] = visualisationMultiplier * wr[j][numPrb - 1];
            }
            makePtsWeightList(tetMode, numPts, mesh.tetList, faceList, edgeList, vertexList, wsum, ptsColour);
        }
        visualise(data, outputGeom, ptsColour, mIndex);
    }

    return MS::kSuccess;
}

MStatus probeDeformerARAPNode::initialize() {
    MFnTypedAttribute tAttr;
    MFnNumericAttribute nAttr;
    MFnEnumAttribute eAttr;
    MFnMatrixAttribute mAttr;
    MRampAttribute rAttr;

    aARAP = nAttr.create("arap", "arap", MFnNumericData::kBoolean, true);
    nAttr.setStorable(false);
    nAttr.setKeyable(false);
    nAttr.setHidden(true);
    addAttribute(aARAP);

    aComputeWeight = nAttr.create("computeWeight", "computeWeight", MFnNumericData::kBoolean, true);
    nAttr.setStorable(false);
    nAttr.setKeyable(false);
    nAttr.setHidden(true);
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
    attributeAffects(aInitMatrix, aARAP);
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
    eAttr.setKeyable(false);
    addAttribute(aBlendMode);
    attributeAffects(aBlendMode, outputGeom);

    aRotationConsistency = nAttr.create("rotationConsistency", "rc", MFnNumericData::kBoolean, false);
    nAttr.setKeyable(false);
    nAttr.setStorable(true);
    addAttribute(aRotationConsistency);
    attributeAffects(aRotationConsistency, outputGeom);

    aFrechetSum = nAttr.create("frechetSum", "fs", MFnNumericData::kBoolean, false);
    nAttr.setKeyable(false);
    nAttr.setStorable(true);
    addAttribute(aFrechetSum);
    attributeAffects(aFrechetSum, outputGeom);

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
    eAttr.addField("cut-off", WM_CUTOFF_DISTANCE);
    eAttr.addField("draw", WM_DRAW);
    eAttr.addField("gaussian", WM_GAUSSIAN);
    eAttr.addField("harmonic-cotan", WM_HARMONIC_COTAN);
    eAttr.setStorable(true);
    eAttr.setKeyable(false);
    addAttribute(aWeightMode);
    attributeAffects(aWeightMode, outputGeom);
    attributeAffects(aWeightMode, aComputeWeight);

    aConstraintMode = eAttr.create("constraintMode", "ctm", CONSTRAINT_NEIGHBOUR);
    eAttr.addField("neighbour", CONSTRAINT_NEIGHBOUR);
    eAttr.addField("closestFace", CONSTRAINT_CLOSEST);
    eAttr.setStorable(true);
    eAttr.setKeyable(false);
    addAttribute(aConstraintMode);
    attributeAffects(aConstraintMode, outputGeom);
    attributeAffects(aConstraintMode, aARAP);

    aTetMode = eAttr.create("tetMode", "tm", TM_FACE);
    eAttr.addField("face", TM_FACE);
    eAttr.addField("edge", TM_EDGE);
    eAttr.addField("vertex", TM_VERTEX);
    eAttr.addField("vface", TM_VFACE);
    eAttr.setStorable(true);
    eAttr.setKeyable(false);
    addAttribute(aTetMode);
    attributeAffects(aTetMode, outputGeom);
    attributeAffects(aTetMode, aARAP);
    attributeAffects(aTetMode, aComputeWeight);

    aWorldMode = nAttr.create("worldMode", "wrldmd", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    nAttr.setKeyable(false);
    addAttribute(aWorldMode);
    attributeAffects(aWorldMode, outputGeom);
    attributeAffects(aWorldMode, aARAP);

    aEffectRadius = nAttr.create("effectRadius", "er", MFnNumericData::kDouble, 8.0);
    nAttr.setMin(1e-6);
    nAttr.setStorable(true);
    addAttribute(aEffectRadius);
    attributeAffects(aEffectRadius, outputGeom);
    attributeAffects(aEffectRadius, aComputeWeight);

    aTransWeight = nAttr.create("translationWeight", "tw", MFnNumericData::kDouble, 1e-20);
    nAttr.setStorable(true);
    addAttribute(aTransWeight);
    attributeAffects(aTransWeight, outputGeom);
    attributeAffects(aTransWeight, aARAP);

    aAreaWeighted = nAttr.create("areaWeighted", "aw", MFnNumericData::kBoolean, true);
    nAttr.setStorable(true);
    addAttribute(aAreaWeighted);
    attributeAffects(aAreaWeighted, outputGeom);
    attributeAffects(aAreaWeighted, aARAP);
    attributeAffects(aAreaWeighted, aComputeWeight);

    aNeighbourWeighting = nAttr.create("neighbourWeighting", "nghbrw", MFnNumericData::kBoolean, false);
    nAttr.setStorable(true);
    addAttribute(aNeighbourWeighting);
    attributeAffects(aNeighbourWeighting, outputGeom);
    attributeAffects(aNeighbourWeighting, aComputeWeight);

    aConstraintWeight = nAttr.create("constraintWeight", "cw", MFnNumericData::kDouble, 0.05);
    nAttr.setStorable(true);
    addAttribute(aConstraintWeight);
    attributeAffects(aConstraintWeight, outputGeom);
    attributeAffects(aConstraintWeight, aARAP);

    aNormExponent = nAttr.create("normExponent", "ne", MFnNumericData::kDouble, 2.0);
    nAttr.setStorable(true);
    addAttribute(aNormExponent);
    attributeAffects(aNormExponent, outputGeom);
    attributeAffects(aNormExponent, aARAP);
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
    attributeAffects(aAlgorithmVersion, aARAP);
    attributeAffects(aAlgorithmVersion, aComputeWeight);

    aIteration = nAttr.create("iteration", "it", MFnNumericData::kShort, 3);
    nAttr.setMin(1);
    nAttr.setStorable(true);
    addAttribute(aIteration);
    attributeAffects(aIteration, outputGeom);

    aConstraintRadius = nAttr.create("constraintRadius", "cr", MFnNumericData::kDouble, 1.5);
    nAttr.setMin(1e-6);
    nAttr.setStorable(true);
    addAttribute(aConstraintRadius);
    attributeAffects(aConstraintRadius, outputGeom);
    attributeAffects(aConstraintRadius, aARAP);

    aVisualisationMode = eAttr.create("visualisationMode", "vm", VM_OFF);
    eAttr.addField("off", VM_OFF);
    eAttr.addField("energy", VM_ENERGY);
    eAttr.addField("effect", VM_EFFECT);
    eAttr.addField("constraint", VM_CONSTRAINT);
    eAttr.addField("stiffness", VM_STIFFNESS);
    eAttr.setStorable(true);
    addAttribute(aVisualisationMode);
    attributeAffects(aVisualisationMode, outputGeom);

    aVisualisationMultiplier = nAttr.create("visualisationMultiplier", "vmp", MFnNumericData::kDouble, 1.0);
    nAttr.setStorable(true);
    addAttribute(aVisualisationMultiplier);
    attributeAffects(aVisualisationMultiplier, outputGeom);

    aStiffness = eAttr.create("stiffnessMode", "stfm", SM_NONE);
    eAttr.addField("off", SM_NONE);
    eAttr.addField("painted weight", SM_PAINT);
    eAttr.addField("learn", SM_LEARN);
    eAttr.setStorable(true);
    addAttribute(aStiffness);
    attributeAffects(aStiffness, outputGeom);
    attributeAffects(aStiffness, aARAP);

    aSupervisedMesh = tAttr.create("supervisedMesh", "svmesh", MFnData::kMesh);
    tAttr.setStorable(true);
    tAttr.setArray(true);
    tAttr.setUsesArrayDataBuilder(true);
    addAttribute(aSupervisedMesh);
    attributeAffects(aSupervisedMesh, outputGeom);
    attributeAffects(aSupervisedMesh, aARAP);

    aProbeWeight = nAttr.create("probeWeight", "prw", MFnNumericData::kDouble, 1.0);
    nAttr.setArray(true);
    nAttr.setStorable(true);
    nAttr.setUsesArrayDataBuilder(true);
    addAttribute(aProbeWeight);
    attributeAffects(aProbeWeight, outputGeom);
    attributeAffects(aProbeWeight, aComputeWeight);

    aProbeConstraintRadius = nAttr.create("probeConstraintRadius", "prcr", MFnNumericData::kDouble, 1.0);
    nAttr.setArray(true);
    nAttr.setStorable(true);
    nAttr.setUsesArrayDataBuilder(true);
    addAttribute(aProbeConstraintRadius);
    attributeAffects(aProbeConstraintRadius, outputGeom);
    attributeAffects(aProbeConstraintRadius, aARAP);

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

    attributeAffects(weightList, aARAP);
    attributeAffects(aWorldMode, aComputeWeight);
    return MS::kSuccess;
}

MStatus probeDeformerARAPNode::accessoryNodeSetup(MDagModifier& /*cmd*/) {
    MStatus stat;
    MObject thisNode = thisMObject();
    MRampAttribute rWeightCurveR(thisNode, probeDeformerARAPNode::aWeightCurveR, &stat);
    MRampAttribute rWeightCurveS(thisNode, probeDeformerARAPNode::aWeightCurveS, &stat);
    MRampAttribute rWeightCurveL(thisNode, probeDeformerARAPNode::aWeightCurveL, &stat);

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

void probeDeformerARAPNode::postConstructor() {
    setDeformationDetails(kDeformsColors);
}

MStatus initializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj, "Shizuo KAJI", "0.3", "Any");
    status = plugin.registerNode(probeDeformerARAPNode::nodeName, probeDeformerARAPNode::id,
                                 probeDeformerARAPNode::creator, probeDeformerARAPNode::initialize,
                                 MPxNode::kDeformerNode);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    MGlobal::executeCommand("makePaintable -attrType multiFloat -sm deformer probeDeformerARAP weights;");
    return status;
}

MStatus uninitializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj);
    status = plugin.deregisterNode(probeDeformerARAPNode::id);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    MGlobal::executeCommand("makePaintable -attrType multiFloat -sm deformer probeDeformerARAP weights;");
    return status;
}
