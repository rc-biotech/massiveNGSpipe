<rules>
{{skill}}
</rules>

<task>
Mode: {{mode}}.
- fill: the label columns of the listed runs are a regex draft (often empty). Propose the value of every label
  column the packet supports.
- review: the labels are already curated. Propose a fix only where the packet contradicts a label or a label breaks
  the rules; correct labels in another style are left alone.
Give one `fixes` entry per (column, new value) with all runs that get it. `new` = "" clears a cell. Runs are named
by the `Run` column. Do not repeat values that are already present. Put open questions in `review`.
Output: one JSON object, schema: {{schema}}
</task>

<study_packet>
{{packet}}
</study_packet>
