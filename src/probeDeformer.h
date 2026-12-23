/**
 * @file probeDeformer.h
 * @brief Probe Deformer plugin for Maya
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
#include <unsupported/Eigen/MatrixFunctions>
#include <Eigen/Sparse>

#include "affinelib.h"
#include "tetrise.h"
#include "MeshMaya.h"
#include "laplacian.h"
#include "deformerConst.h"
#include "blendAff.h"
#include "distance.h"

using namespace Eigen;

typedef SparseMatrix<double> SpMat;
typedef Triplet<double> T;

class probeDeformerNode : public MPxDeformerNode {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    probeDeformerNode() : weightGen(1) {}
    virtual MStatus deform(MDataBlock& data, MItGeometry& itGeo, const MMatrix& localToWorldMatrix, unsigned int mIndex);
    virtual MStatus accessoryNodeSetup(MDagModifier& cmd);
    static void* creator();
    static MStatus initialize();
    void postConstructor();

    static MTypeId id;
    static MString nodeName;
    static MObject aInitMatrix;
    static MObject aMatrix;
    static MObject aBlendMode;
    static MObject aWorldMode;
    static MObject aWeightMode;
    static MObject aWeightCurveR;
    static MObject aWeightCurveS;
    static MObject aWeightCurveL;
    static MObject aEffectRadius;
    static MObject aNormaliseWeight;
    static MObject aRotationConsistency;
    static MObject aFrechetSum;
    static MObject aNormExponent;
    static MObject aVisualisationMode;
    static MObject aProbeWeight;
    static MObject aComputeWeight;
    static MObject aVisualisationMultiplier;
    static MObject aAreaWeighted;
    static MObject aNeighbourWeighting;
    static MObject aWeightSmoothness;
    static MObject aAlgorithmVersion;

private:
    uint64_t weightGen;

    struct GeomState {
        EIGEN_MAKE_ALIGNED_OPERATOR_NEW
        uint64_t appliedWeightGen = 0;
        Laplacian M;
        BlendAff B;
        Distance D;
        std::vector<T> constraint;
        std::vector<std::vector<double>> wr, ws, wl;
        std::vector<unsigned int> prevProbeIndices;
        MMatrix prevLocalToWorld;
        bool hasPrevTransform = false;
        int numPrb = 0;
        int numPts = 0;
    };
    std::map<unsigned int, std::unique_ptr<GeomState>> geomStates;
};
