#pragma once
// FEM.h
// ------------------
// En-tête parapluie (umbrella header) pour l'ensemble des modules FEM :
//   - Quadrature (GaussPoint2D, règles 2x2, 3 points tri, 3x3)
//   - ShapeFunctions (fonctions de forme et gradients T3, Q4, T6, Q8)
//   - ReferenceElement (ElementT3, ElementQ4, ElementT6, ElementQ8)
//   - ElementIntegrator (intégration variationnelle Gauss sur élément)

#include "Mesh/include/FEM/Quadrature.h"
#include "Mesh/include/FEM/ShapeFunctions.h"
#include "Mesh/include/FEM/ReferenceElement.h"
#include "Mesh/include/FEM/ElementIntegrator.h"
