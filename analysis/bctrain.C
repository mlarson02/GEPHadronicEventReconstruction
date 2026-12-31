#include "StoreGate/ReadCondHandleKey.h"

#include "LumiBlockData/BunchCrossingCondData.h"

SG::ReadCondHandleKey<BunchCrossingCondData> m_bunchCrossingKey{
    this, "BunchCrossingKey", "BunchCrossingData", "Key BunchCrossing CDO"};

in initialize():

ATH_CHECK(m_bunchCrossingKey.initialize());


const auto bcid = eventInfo->bcid();

int fromFront = -1, fromTail = -1;
bool filled = false;

SG::ReadCondHandle<BunchCrossingCondData> bcidHdl(m_bunchCrossingKey);
if (bcidHdl.isValid()) {
  const BunchCrossingCondData* bcData = *bcidHdl;
  filled = bcData->isFilled(bcid);
  const int dFront = bcData->distanceFromFront(
      bcid, BunchCrossingCondData::BunchCrossings);
  if (dFront >= 0) fromFront = dFront;
  const int dTail = bcData->distanceFromTail(
      bcid, BunchCrossingCondData::BunchCrossings);
  if (dTail >= 0) fromTail = dTail;
}
// head/bulk/tail split used in our data study:
//   head: fromFront <= 5,  tail: fromFront >= 25,  bulk: in between