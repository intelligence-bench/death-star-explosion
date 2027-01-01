// common.h - what the simulation, the renderer and the developer share.
#pragma once
#include <stdint.h>
#include <vector_types.h>

// A camera: where it stands, what is right, up and ahead of it, and half the height of the picture one unit ahead
struct CamPose {
  float3 p, r, u, f;
  float tanv;
};
#define CAM_TS 9  // so many of them from when the shutter opens until it closes, where it matters
