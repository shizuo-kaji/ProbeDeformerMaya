/**
 * @file probeDeformerARAP.h
 * @brief Probe Deformer ARAP plugin for Maya
 * @section LICENSE The MIT License
 * @version 0.30
 * @date 2026
 * @author Shizuo KAJI
 */

#pragma once

#include <maya/MFnPlugin.h>

#include <cstdint>
#include <map>
#include <memory>
#include <numeric>
#include <vector>
#include <Eigen/Sparse>
#include <unsupported/Eigen/MatrixFunctions>

#include "affinelib.h"
#include "deformerConst.h"
#include "tetrise.h"
#include "MeshMaya.h"
#include "laplacian.h"
#include "blendAff.h"
#include "distance.h"

using namespace Eigen;

class probeDeformerARAPNode : public MPxDeformerNode {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    probeDeformerARAPNode() : arapGen(1), weightGen(1) {}
    virtual MStatus deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex);
    virtual MStatus accessoryNodeSetup(MDagModifier& cmd);
    void postConstructor();
    static void* creator();
    static MStatus initialize();

    static MTypeId id;
    static MString nodeName;
    static MObject aARAP;
    static MObject aComputeWeight;
    static MObject aInitMatrix;
    static MObject aMatrix;
    static MObject aBlendMode;
    static MObject aTetMode;
    static MObject aWorldMode;
    static MObject aWeightMode;
    static MObject aWeightCurveR;
    static MObject aWeightCurveS;
    static MObject aWeightCurveL;
    static MObject aEffectRadius;
    static MObject aTransWeight;
    static MObject aConstraintWeight;
    static MObject aRotationConsistency;
    static MObject aFrechetSum;
    static MObject aNormExponent;
    static MObject aIteration;
    static MObject aConstraintRadius;
    static MObject aConstraintMode;
    static MObject aVisualisationMode;
    static MObject aVisualisationMultiplier;
    static MObject aSupervisedMesh;
    static MObject aStiffness;
    static MObject aProbeWeight;
    static MObject aProbeConstraintRadius;
    static MObject aNormaliseWeight;
    static MObject aAreaWeighted;
    static MObject aNeighbourWeighting;
    static MObject aWeightSmoothness;
    static MObject aAlgorithmVersion;

private:
    uint64_t arapGen;
    uint64_t weightGen;

    struct GeomState {
        EIGEN_MAKE_ALIGNED_OPERATOR_NEW
        uint64_t appliedArapGen = 0;
        uint64_t appliedWeightGen = 0;
        BlendAff B;
        Distance D;
        Laplacian mesh;
        std::vector<Vector3d> tetCenter;
        std::vector<vertex> vertexList;
        std::vector<edge> edgeList;
        std::vector<int> faceList;
        std::vector<Vector3d> pts, new_pts;
        std::vector<std::vector<double>> wr, ws, wl;
        std::vector<unsigned int> prevProbeIndices;
        MMatrix prevLocalToWorld;
        bool hasPrevTransform = false;
        short isError = 0;
        int numPrb = 0;
        std::vector<T> constraint;
        std::vector<Matrix4d> A, Q, blendedSE;
        std::vector<Matrix3d> blendedR, blendedS;
        std::vector<double> tetEnergy;
    };
    std::map<unsigned int, std::unique_ptr<GeomState>> geomStates;
};
