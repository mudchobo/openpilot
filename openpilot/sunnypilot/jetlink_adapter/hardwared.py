"""
hardwared's Jetlink lines. Ported from zoompilot's HardwaredExt (Copyright (c)
2026-, Zeph Leggett, MIT License).

A Jetson on its own supply outlives the comma, so a shutdown asks it to power off
(jetlink's shutdown_step, which asks once and keeps its own deadline) and
DoShutdown waits until jetlink says it may, or OFF_WAIT_S has passed. hardwared
keeps publishing deviceState through that wait, and no drive may start under
the power-off that follows (powering_off is a startup condition). Asked on
DoShutdown only, never on a reboot: a Jetson powered off at a comma reboot does
not come back.
"""
import time
from collections.abc import Callable

from openpilot.common.swaglog import cloudlog
from openpilot.sunnypilot import jetlink_adapter

# the longest a shutdown waits on the host: jetlink's own deadline
# (SHUTDOWN_TIMEOUT, 25 s) and 5 s, written out so it holds without jetlink
OFF_WAIT_S = 25.0 + 5.0


class JetlinkHardwared:
  def __init__(self, now: Callable[[], float] = time.monotonic) -> None:
    self.now = now
    self.off_ts: float | None = None

  @property
  def powering_off(self) -> bool:
    return self.off_ts is not None

  def alerts(self, set_offroad_alert: Callable[..., None]) -> None:
    # a link the user turned on that cannot come up is otherwise silently absent
    reason = jetlink_adapter.reason()
    set_offroad_alert("Offroad_JetlinkUnavailable", reason is not None, extra_text=reason)

  def shutdown_ready(self, should_shutdown: bool, off_ts: float | None) -> bool:
    """True once hardwared may put DoShutdown. From the first should_shutdown on,
    the power monitor is not consulted again, as upstream shuts down at once."""
    if should_shutdown and self.off_ts is None:
      cloudlog.warning(f"shutting device down, offroad since {off_ts}")
      self.off_ts = self.now()
    wanted = self.off_ts is not None
    # every loop from boot: the first also clears a request an earlier hardwared left
    ready = jetlink_adapter.shutdown_step(wanted, f"comma shutting down, offroad since {off_ts}")
    return wanted and (ready or self.now() - self.off_ts >= OFF_WAIT_S)
