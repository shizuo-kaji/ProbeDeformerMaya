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
        gs.appliedArapGen = arapGen;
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
        for (int i = 0; i < numPrb; i++) {
            B.centre[i] = transPart(initMatrix[i]);
        }
        D.setNum(numPrb, numPts, mesh.numTet);
        D.computeDistTet(tetCenter, B.centre);
        D.findClosestTet();
        D.computeDistPts(pts, B.centre);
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

        constraint.resize(3 * numPrb);
        for (int i = 0; i < numPrb; i++) {
            int ct = D.closestTet[i];
            constraint[3 * i]     = T(i, mesh.tetList[4 * ct], constraintWeight);
            constraint[3 * i + 1] = T(i, mesh.tetList[4 * ct + 1], constraintWeight);
            constraint[3 * i + 2] = T(i, mesh.tetList[4 * ct + 2], constraintWeight);
        }
        if (constraintMode == CONSTRAINT_NEIGHBOUR) {
            std::vector<double> probeConstraintRadius(numPrb);
            MArrayDataHandle hPCR = data.inputArrayValue(aProbeConstraintRadius);
            double constraintRadius = std::max(data.inputValue(aConstraintRadius).asDouble(), 1e-8);
            for (int i = 0; i < numPrb; i++) {
                probeConstraintRadius[i] = readDoubleElementOrDefault(hPCR, activeIndices[i], 1.0);
                double r = constraintRadius * probeConstraintRadius[i];
                if (r <= 1e-12) continue;
                for (int j = 0; j < numPts; j++) {
                    if (D.distPts[i][j] < r) {
                        constraint.push_back(T(i, j, constraintWeight * std::pow((r - D.distPts[i][j]) / r, normExponent)));
                    }
                }
            }
        }
        int numConstraint = static_cast<int>(constraint.size());
        mesh.constraintWeight.resize(numConstraint);
        mesh.constraintVal.resize(numConstraint, numPrb);
        for (int cur = 0; cur < numConstraint; cur++) {
            mesh.constraintWeight[cur] = std::make_pair(constraint[cur].col(), constraint[cur].value());
        }
        isError = static_cast<short>(mesh.ARAPprecompute());
    }

    if (isError > 0) {
        return MS::kFailure;
    }

    if (gs.appliedWeightGen != weightGen || probesChanged || transformChanged) {
        gs.appliedWeightGen = weightGen;
        MArrayDataHandle hPW = data.inputArrayValue(aProbeWeight);
        double effectRadius = std::max(data.inputValue(aEffectRadius).asDouble(), 1e-8);
        std::vector<double> probeWeight(numPrb), probeRadius(numPrb);
        for (int i = 0; i < numPrb; i++) {
            probeWeight[i] = readDoubleElementOrDefault(hPW, activeIndices[i], 1.0);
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
        short weightMode = data.inputValue(aWeightMode).asShort();
        if (weightMode == WM_INV_DISTANCE) {
            for (int j = 0; j < mesh.numTet; j++) {
                double sum = 0.0;
                std::vector<double> idist(numPrb);
                for (int i = 0; i < numPrb; i++) {
                    double d = std::max(D.distTet[i][j], 1e-8);
                    idist[i] = probeRadius[i] / std::pow(d, normExponent);
                    sum += idist[i];
                }
                for (int i = 0; i < numPrb; i++) {
                    wr[j][i] = ws[j][i] = wl[j][i] = (sum > 0.0) ? (idist[i] / sum) : 0.0;
                }
            }
        } else if (weightMode == WM_CUTOFF_DISTANCE) {
            for (int j = 0; j < mesh.numTet; j++) {
                for (int i = 0; i < numPrb; i++) {
                    if (probeRadius[i] <= 1e-12 || D.distTet[i][j] > probeRadius[i]) {
                        wr[j][i] = ws[j][i] = wl[j][i] = 0.0;
                    } else {
                        wr[j][i] = ws[j][i] = wl[j][i] = std::pow((probeRadius[i] - D.distTet[i][j]) / probeRadius[i], normExponent);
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
            std::vector<T> weightConstraint(numPrb);
            for (int i = 0; i < numPrb; i++) {
                weightConstraint[i] = T(i, D.closestPts[i], probeWeight[i]);
            }
            if (data.inputValue(aNeighbourWeighting).asBool()) {
                for (int i = 0; i < numPrb; i++) {
                    for (int j = 0; j < numPts; j++) {
                        if (D.distPts[i][j] < probeRadius[i]) {
                            weightConstraint.push_back(T(i, j, probeWeight[i]));
                        }
                    }
                }
            }
            int numWC = static_cast<int>(weightConstraint.size());
            harmonicWeighting.constraintWeight.resize(numWC);
            harmonicWeighting.constraintVal.resize(numWC, numPrb);
            harmonicWeighting.constraintVal.setZero();
            for (int i = 0; i < numWC; i++) {
                harmonicWeighting.constraintVal(i, weightConstraint[i].row()) = weightConstraint[i].value();
                harmonicWeighting.constraintWeight[i] = std::make_pair(weightConstraint[i].col(), weightConstraint[i].value());
            }
            if (!areaWeighted) {
                harmonicWeighting.tetWeight.assign(harmonicWeighting.numTet, 1.0);
            }
            if (weightMode == WM_HARMONIC_ARAP) {
                harmonicWeighting.computeTetMatrixInverse();
                harmonicWeighting.dim = numPts + harmonicWeighting.numTet;
                isError = static_cast<short>(harmonicWeighting.ARAPprecompute());
            } else {
                harmonicWeighting.dim = numPts;
                isError = static_cast<short>(harmonicWeighting.cotanPrecompute());
            }
            if (isError > 0) return MS::kFailure;
            std::vector<std::vector<double>> w_tet(numPrb);
            harmonicWeighting.harmonicSolve();
            for (int i = 0; i < numPrb; i++) {
                makeTetWeightList(tetMode, mesh.tetList, faceList, edgeList, vertexList, harmonicWeighting.Sol.col(i), w_tet[i]);
                for (int j = 0; j < mesh.numTet; j++) {
                    wr[j][i] = ws[j][i] = wl[j][i] = w_tet[i][j];
                }
            }
        }
        short normaliseWeightMode = data.inputValue(aNormaliseWeight).asShort();
        for (int j = 0; j < mesh.numTet; j++) {
            D.normaliseWeight(normaliseWeightMode, wr[j]);
            D.normaliseWeight(normaliseWeightMode, ws[j]);
            D.normaliseWeight(normaliseWeightMode, wl[j]);
        }
    }

    B.rotationConsistency = data.inputValue(aRotationConsistency).asBool();
    bool frechetSum = data.inputValue(aFrechetSum).asBool();
    blendedSE.resize(mesh.numTet);
    blendedR.resize(mesh.numTet);
    blendedS.resize(mesh.numTet);
    A.resize(mesh.numTet);
    for (int i = 0; i < numPrb; i++) {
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
        if (blendMode == BM_SRL) {
            blendedS[j] = expSym(blendMat(B.logS, ws[j]));
            Vector3d l = blendMat(B.L, wl[j]);
            blendedR[j] = frechetSum ? frechetSO(B.R, wr[j]) : expSO(blendMat(B.logR, wr[j]));
            A[j] = pad(blendedS[j] * blendedR[j], l);
        } else if (blendMode == BM_SSE) {
            blendedS[j] = expSym(blendMat(B.logS, ws[j]));
            blendedSE[j] = expSE(blendMat(B.logSE, wr[j]));
            A[j] = pad(blendedS[j], Vector3d::Zero()) * blendedSE[j];
        } else if (blendMode == BM_LOG3) {
            blendedR[j] = blendMat(B.logGL, wr[j]).exp();
            Vector3d l = blendMat(B.L, wl[j]);
            A[j] = pad(blendedR[j], l);
        } else if (blendMode == BM_LOG4) {
            A[j] = blendMat(B.logAff, wr[j]).exp();
        } else if (blendMode == BM_SQL) {
            Vector4d q = blendQuat(B.quat, wr[j]);
            Vector3d l = blendMat(B.L, wl[j]);
            blendedS[j] = blendMatLin(B.S, ws[j]);
            Quaternion<double> RQ(q[3], q[0], q[1], q[2]);
            RQ.normalize();
            blendedR[j] = RQ.toRotationMatrix().transpose();
            A[j] = pad(blendedS[j] * blendedR[j], l);
        } else if (blendMode == BM_AFF) {
            A[j] = blendMatLin(B.Aff, wr[j]);
        }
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
                A[i].block<3, 3>(0, 0) = blendedS[i] * newR;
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

    aBlendMode = eAttr.create("blendMode", "bm", BM_SRL);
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

    aWeightMode = eAttr.create("weightMode", "wtm", WM_HARMONIC_COTAN);
    eAttr.addField("inverse", WM_INV_DISTANCE);
    eAttr.addField("cut-off", WM_CUTOFF_DISTANCE);
    eAttr.addField("draw", WM_DRAW);
    eAttr.addField("harmonic-cotan", WM_HARMONIC_COTAN);
    eAttr.setStorable(true);
    eAttr.setKeyable(false);
    addAttribute(aWeightMode);
    attributeAffects(aWeightMode, outputGeom);
    attributeAffects(aWeightMode, aComputeWeight);

    aConstraintMode = eAttr.create("constraintMode", "ctm", CONSTRAINT_CLOSEST);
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

    aAreaWeighted = nAttr.create("areaWeighted", "aw", MFnNumericData::kBoolean, false);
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
    attributeAffects(aNeighbourWeighting, aARAP);

    aConstraintWeight = nAttr.create("constraintWeight", "cw", MFnNumericData::kDouble, 1.0);
    nAttr.setStorable(true);
    addAttribute(aConstraintWeight);
    attributeAffects(aConstraintWeight, outputGeom);
    attributeAffects(aConstraintWeight, aARAP);

    aNormExponent = nAttr.create("normExponent", "ne", MFnNumericData::kDouble, 1.0);
    nAttr.setStorable(true);
    addAttribute(aNormExponent);
    attributeAffects(aNormExponent, outputGeom);
    attributeAffects(aNormExponent, aARAP);
    attributeAffects(aNormExponent, aComputeWeight);

    aIteration = nAttr.create("iteration", "it", MFnNumericData::kShort, 1);
    nAttr.setMin(1);
    nAttr.setStorable(true);
    addAttribute(aIteration);
    attributeAffects(aIteration, outputGeom);

    aConstraintRadius = nAttr.create("constraintRadius", "cr", MFnNumericData::kDouble, 1.0);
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

    MGlobal::executeCommand("makePaintable -attrType multiFloat -sm deformer probeDeformerARAP weights;");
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
    return status;
}

MStatus uninitializePlugin(MObject obj) {
    MStatus status;
    MFnPlugin plugin(obj);
    status = plugin.deregisterNode(probeDeformerARAPNode::id);
    CHECK_MSTATUS_AND_RETURN_IT(status);
    return status;
}
