"""
Set speed held on the dashboard reading.

Hyundai/Kia/Genesis clusters show more than the wheel speed (on a Palisade 2023: about +4 km/h at 100 km/h), and
upstream holds the set speed as a wheel speed, so "100" cruises with the cluster showing 104-105. When enabled, the set
speed is a cluster reading instead, like carrotpilot's vCluRatio: the planner scales the cruise target by
vEgo / vEgoCluster, and SET captures the speed the cluster shows. Only the cruise target changes; leads, stops, speed
limit, vision and map targets do not.
"""
import numpy as np

from openpilot.common.filter_simple import FirstOrderFilter

MIN_SPEED = 5.0  # m/s, below this the integer cluster speed is too coarse to divide by
RATIO_MIN = 0.85  # vEgo / vEgoCluster, sanity range; a Palisade 2023 measures 0.88 at 25 km/h and 0.956 at 100 km/h
RATIO_MAX = 1.0
RATIO_RC = 2.0  # s, smooths the 1 km/h cluster steps (0.5 % at 100 km/h)


def cluster_set_speed_enabled(CP) -> bool:
  return CP.brand == "hyundai" and CP.openpilotLongitudinalControl and not CP.pcmCruise


class ClusterSpeedRatio:
  def __init__(self, CP, dt: float):
    self.enabled = cluster_set_speed_enabled(CP)
    self.filter = FirstOrderFilter(1.0, RATIO_RC, dt, initialized=False)

  @property
  def ratio(self) -> float:
    return float(self.filter.x) if self.enabled else 1.0

  def update(self, v_ego: float, v_ego_cluster: float) -> float:
    """Returns the factor from a set speed on the cluster to a wheel speed target."""
    if self.enabled and v_ego > MIN_SPEED and v_ego_cluster > MIN_SPEED:
      self.filter.update(float(np.clip(v_ego / v_ego_cluster, RATIO_MIN, RATIO_MAX)))
    return self.ratio
