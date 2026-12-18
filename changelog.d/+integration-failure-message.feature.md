Forward and backward integration failure messages now include the reason
reported by CVODES/IDAS, with its message identifier (e.g.,
`[cvodes:CVode:TOO_MUCH_WORK] At t = 1, mxstep steps taken before reaching
tout.`). So far, this was only available as a separate debug message
([#2558](https://github.com/AMICI-dev/AMICI/issues/2558)).
