#!/usr/bin/env python3
"""
BLAST Oligo Analyzer GUI

A Tkinter-based graphical user interface for the BLAST Oligo Analyzer module.
Allows users to input all parameters, import FASTA files for oligos, run analysis,
and view results.

Usage:
    python blast_oligo_gui.py
"""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import json
import threading
import re
from datetime import datetime
from pathlib import Path

# Import the analyzer module
try:
    from blast_oligo_analyzer import run_blast_oligo_analysis
except ImportError:
    run_blast_oligo_analysis = None


class OligoTableFrame(ttk.LabelFrame):
    """Frame containing editable table for oligos."""
    
    def __init__(self, parent, **kwargs):
        super().__init__(parent, text="Oligos (Primers/Probes)", **kwargs)
        self._setup_ui()
    
    def _setup_ui(self):
        # Toolbar
        toolbar = ttk.Frame(self)
        toolbar.pack(fill=tk.X, padx=5, pady=5)
        
        ttk.Button(toolbar, text="Add Row", command=self._add_row).pack(side=tk.LEFT, padx=2)
        ttk.Button(toolbar, text="Remove Selected", command=self._remove_selected).pack(side=tk.LEFT, padx=2)
        ttk.Button(toolbar, text="Import FASTA", command=self._import_fasta).pack(side=tk.LEFT, padx=2)
        ttk.Button(toolbar, text="Clear All", command=self._clear_all).pack(side=tk.LEFT, padx=2)
        
        # Treeview for oligos
        columns = ("id", "sequence")
        self.tree = ttk.Treeview(self, columns=columns, show="headings", height=6)
        self.tree.heading("id", text="ID")
        self.tree.heading("sequence", text="Sequence")
        self.tree.column("id", width=150, minwidth=100)
        self.tree.column("sequence", width=400, minwidth=200)
        
        # Scrollbar
        scrollbar = ttk.Scrollbar(self, orient=tk.VERTICAL, command=self.tree.yview)
        self.tree.configure(yscrollcommand=scrollbar.set)
        
        self.tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(5, 0), pady=5)
        scrollbar.pack(side=tk.RIGHT, fill=tk.Y, padx=(0, 5), pady=5)
        
        # Bind double-click for editing
        self.tree.bind("<Double-1>", self._on_double_click)
    
    def _add_row(self):
        """Add a new empty row to the table."""
        dialog = OligoEditDialog(self, "Add Oligo", "", "")
        if dialog.result:
            self.tree.insert("", tk.END, values=dialog.result)
    
    def _remove_selected(self):
        """Remove selected rows from the table."""
        selected = self.tree.selection()
        if selected:
            for item in selected:
                self.tree.delete(item)
    
    def _clear_all(self):
        """Clear all rows from the table."""
        if messagebox.askyesno("Confirm", "Clear all oligos?"):
            for item in self.tree.get_children():
                self.tree.delete(item)
    
    def _on_double_click(self, event):
        """Handle double-click to edit a row."""
        item = self.tree.identify_row(event.y)
        if item:
            values = self.tree.item(item, "values")
            dialog = OligoEditDialog(self, "Edit Oligo", values[0], values[1])
            if dialog.result:
                self.tree.item(item, values=dialog.result)
    
    def _import_fasta(self):
        """Import oligos from a FASTA file."""
        filepath = filedialog.askopenfilename(
            title="Select FASTA File",
            filetypes=[
                ("FASTA files", "*.fasta *.fa *.fna *.fas"),
                ("All files", "*.*")
            ]
        )
        if not filepath:
            return
        
        try:
            oligos = self._parse_fasta(filepath)
            if oligos:
                # Ask whether to replace or append
                if self.tree.get_children():
                    response = messagebox.askyesnocancel(
                        "Import FASTA",
                        f"Found {len(oligos)} sequence(s).\n\n"
                        "Yes = Replace existing oligos\n"
                        "No = Append to existing oligos\n"
                        "Cancel = Abort import"
                    )
                    if response is None:
                        return
                    if response:  # Yes - replace
                        self._clear_all_silent()
                
                for oligo in oligos:
                    self.tree.insert("", tk.END, values=(oligo["id"], oligo["sequence"]))
                
                messagebox.showinfo("Success", f"Imported {len(oligos)} sequence(s)")
            else:
                messagebox.showwarning("Warning", "No valid sequences found in file")
        except Exception as e:
            messagebox.showerror("Error", f"Failed to parse FASTA file:\n{str(e)}")
    
    def _parse_fasta(self, filepath):
        """Parse a FASTA file and return list of oligo dicts."""
        oligos = []
        current_id = None
        current_seq = []
        
        with open(filepath, 'r') as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                
                if line.startswith('>'):
                    # Save previous sequence if exists
                    if current_id and current_seq:
                        oligos.append({
                            "id": current_id,
                            "sequence": "".join(current_seq)
                        })
                    
                    # Start new sequence
                    # Take everything after '>' up to first whitespace as ID
                    header = line[1:].strip()
                    current_id = header.split()[0] if header else f"seq_{len(oligos)+1}"
                    current_seq = []
                else:
                    # Sequence line - remove whitespace and add
                    seq_part = re.sub(r'\s+', '', line).upper()
                    current_seq.append(seq_part)
        
        # Don't forget the last sequence
        if current_id and current_seq:
            oligos.append({
                "id": current_id,
                "sequence": "".join(current_seq)
            })
        
        return oligos
    
    def _clear_all_silent(self):
        """Clear all rows without confirmation."""
        for item in self.tree.get_children():
            self.tree.delete(item)
    
    def get_oligos(self):
        """Return list of oligo dicts from the table."""
        oligos = []
        for item in self.tree.get_children():
            values = self.tree.item(item, "values")
            oligos.append({
                "id": values[0],
                "sequence": values[1]
            })
        return oligos
    
    def set_oligos(self, oligos):
        """Set oligos from a list of dicts."""
        self._clear_all_silent()
        for oligo in oligos:
            self.tree.insert("", tk.END, values=(oligo["id"], oligo["sequence"]))


class OligoEditDialog(tk.Toplevel):
    """Dialog for adding/editing an oligo."""
    
    def __init__(self, parent, title, oligo_id="", sequence=""):
        super().__init__(parent)
        self.title(title)
        self.result = None
        self.transient(parent)
        self.grab_set()
        
        # Center the dialog
        self.geometry("500x150")
        
        # ID field
        ttk.Label(self, text="ID:").grid(row=0, column=0, padx=10, pady=10, sticky=tk.W)
        self.id_var = tk.StringVar(value=oligo_id)
        self.id_entry = ttk.Entry(self, textvariable=self.id_var, width=50)
        self.id_entry.grid(row=0, column=1, padx=10, pady=10, sticky=tk.EW)
        
        # Sequence field
        ttk.Label(self, text="Sequence:").grid(row=1, column=0, padx=10, pady=10, sticky=tk.W)
        self.seq_var = tk.StringVar(value=sequence)
        self.seq_entry = ttk.Entry(self, textvariable=self.seq_var, width=50)
        self.seq_entry.grid(row=1, column=1, padx=10, pady=10, sticky=tk.EW)
        
        # Buttons
        btn_frame = ttk.Frame(self)
        btn_frame.grid(row=2, column=0, columnspan=2, pady=20)
        ttk.Button(btn_frame, text="OK", command=self._on_ok).pack(side=tk.LEFT, padx=10)
        ttk.Button(btn_frame, text="Cancel", command=self._on_cancel).pack(side=tk.LEFT, padx=10)
        
        self.columnconfigure(1, weight=1)
        
        self.id_entry.focus_set()
        self.bind("<Return>", lambda e: self._on_ok())
        self.bind("<Escape>", lambda e: self._on_cancel())
        
        self.wait_window()
    
    def _on_ok(self):
        oligo_id = self.id_var.get().strip()
        sequence = self.seq_var.get().strip().upper()
        
        if not oligo_id:
            messagebox.showwarning("Warning", "ID is required", parent=self)
            return
        if not sequence:
            messagebox.showwarning("Warning", "Sequence is required", parent=self)
            return
        
        self.result = (oligo_id, sequence)
        self.destroy()
    
    def _on_cancel(self):
        self.destroy()


class BlastOligoAnalyzerGUI:
    """Main GUI application for BLAST Oligo Analyzer."""
    
    def __init__(self, root):
        self.root = root
        self.root.title("BLAST Oligo Analyzer")
        self.root.geometry("950x850")
        
        # Variables
        self.is_running = False
        
        self._setup_ui()
    
    def _setup_ui(self):
        """Set up the main UI."""
        # Create main notebook for tabs
        self.notebook = ttk.Notebook(self.root)
        self.notebook.pack(fill=tk.BOTH, expand=True, padx=10, pady=10)
        
        # Input tab
        input_frame = ttk.Frame(self.notebook)
        self.notebook.add(input_frame, text="Input Parameters")
        self._setup_input_tab(input_frame)
        
        # Results tab
        results_frame = ttk.Frame(self.notebook)
        self.notebook.add(results_frame, text="Results")
        self._setup_results_tab(results_frame)
    
    def _setup_input_tab(self, parent):
        """Set up the input parameters tab."""
        # Create a canvas with scrollbar for the input form
        canvas = tk.Canvas(parent)
        scrollbar = ttk.Scrollbar(parent, orient="vertical", command=canvas.yview)
        scrollable_frame = ttk.Frame(canvas)
        
        scrollable_frame.bind(
            "<Configure>",
            lambda e: canvas.configure(scrollregion=canvas.bbox("all"))
        )
        
        canvas.create_window((0, 0), window=scrollable_frame, anchor="nw")
        canvas.configure(yscrollcommand=scrollbar.set)
        
        # Pack scrollbar and canvas
        scrollbar.pack(side=tk.RIGHT, fill=tk.Y)
        canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        
        # Enable mousewheel scrolling
        def _on_mousewheel(event):
            canvas.yview_scroll(int(-1*(event.delta/120)), "units")
        canvas.bind_all("<MouseWheel>", _on_mousewheel)
        
        # Required Parameters Section
        req_frame = ttk.LabelFrame(scrollable_frame, text="Required Parameters")
        req_frame.pack(fill=tk.X, padx=10, pady=5)
        
        # Email
        row = 0
        ttk.Label(req_frame, text="Email:").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.email_var = tk.StringVar()
        ttk.Entry(req_frame, textvariable=self.email_var, width=40).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        ttk.Label(req_frame, text="(Required by NCBI)").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        
        # Tax ID
        row += 1
        ttk.Label(req_frame, text="Taxonomy ID:").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.tax_id_var = tk.StringVar()
        ttk.Entry(req_frame, textvariable=self.tax_id_var, width=20).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        ttk.Label(req_frame, text="(e.g., 9606 for human)").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        
        # Date From
        row += 1
        ttk.Label(req_frame, text="Date From:").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.date_from_var = tk.StringVar(value="2020/01/01")
        ttk.Entry(req_frame, textvariable=self.date_from_var, width=20).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        ttk.Label(req_frame, text="(YYYY/MM/DD)").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        
        # Date To
        row += 1
        ttk.Label(req_frame, text="Date To:").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        today = datetime.now().strftime("%Y/%m/%d")
        self.date_to_var = tk.StringVar(value=today)
        ttk.Entry(req_frame, textvariable=self.date_to_var, width=20).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        ttk.Label(req_frame, text="(YYYY/MM/DD)").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        
        # Reference Sequence Section
        ref_frame = ttk.LabelFrame(scrollable_frame, text="Reference Sequence")
        ref_frame.pack(fill=tk.X, padx=10, pady=5)
        
        ref_toolbar = ttk.Frame(ref_frame)
        ref_toolbar.pack(fill=tk.X, padx=5, pady=5)
        ttk.Button(ref_toolbar, text="Import from FASTA", command=self._import_ref_fasta).pack(side=tk.LEFT, padx=2)
        ttk.Button(ref_toolbar, text="Clear", command=self._clear_ref_seq).pack(side=tk.LEFT, padx=2)
        
        self.ref_seq_text = scrolledtext.ScrolledText(ref_frame, height=5, width=80, wrap=tk.WORD)
        self.ref_seq_text.pack(fill=tk.X, padx=5, pady=5)
        
        # Oligos Section
        self.oligo_table = OligoTableFrame(scrollable_frame)
        self.oligo_table.pack(fill=tk.X, padx=10, pady=5)
        
        # BLAST Parameters Section
        blast_frame = ttk.LabelFrame(scrollable_frame, text="BLAST Parameters")
        blast_frame.pack(fill=tk.X, padx=10, pady=5)
        
        row = 0
        ttk.Label(blast_frame, text="Min Identity (%):").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.blast_identity_var = tk.StringVar(value="70.0")
        ttk.Entry(blast_frame, textvariable=self.blast_identity_var, width=10).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        
        ttk.Label(blast_frame, text="Min Coverage (%):").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        self.blast_coverage_var = tk.StringVar(value="50.0")
        ttk.Entry(blast_frame, textvariable=self.blast_coverage_var, width=10).grid(row=row, column=3, padx=10, pady=5, sticky=tk.W)
        
        row += 1
        ttk.Label(blast_frame, text="Timeout (seconds):").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.blast_timeout_var = tk.StringVar(value="300")
        ttk.Entry(blast_frame, textvariable=self.blast_timeout_var, width=10).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        
        # Aligner Parameters Section
        aligner_frame = ttk.LabelFrame(scrollable_frame, text="Aligner Parameters")
        aligner_frame.pack(fill=tk.X, padx=10, pady=5)
        
        row = 0
        ttk.Label(aligner_frame, text="Mode:").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.aligner_mode_var = tk.StringVar(value="local")
        mode_combo = ttk.Combobox(aligner_frame, textvariable=self.aligner_mode_var, 
                                   values=["local", "global"], state="readonly", width=10)
        mode_combo.grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        
        row += 1
        ttk.Label(aligner_frame, text="Match Score:").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.match_score_var = tk.StringVar(value="2.0")
        ttk.Entry(aligner_frame, textvariable=self.match_score_var, width=10).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        
        ttk.Label(aligner_frame, text="Mismatch Score:").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        self.mismatch_score_var = tk.StringVar(value="-1.0")
        ttk.Entry(aligner_frame, textvariable=self.mismatch_score_var, width=10).grid(row=row, column=3, padx=10, pady=5, sticky=tk.W)
        
        row += 1
        ttk.Label(aligner_frame, text="Open Gap Score:").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.open_gap_var = tk.StringVar(value="-2.0")
        ttk.Entry(aligner_frame, textvariable=self.open_gap_var, width=10).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        
        ttk.Label(aligner_frame, text="Extend Gap Score:").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        self.extend_gap_var = tk.StringVar(value="-0.5")
        ttk.Entry(aligner_frame, textvariable=self.extend_gap_var, width=10).grid(row=row, column=3, padx=10, pady=5, sticky=tk.W)
        
        # Oligo Analysis Parameters
        oligo_params_frame = ttk.LabelFrame(scrollable_frame, text="Oligo Analysis Parameters")
        oligo_params_frame.pack(fill=tk.X, padx=10, pady=5)
        
        row = 0
        ttk.Label(oligo_params_frame, text="Min Oligo Coverage (0-1):").grid(row=row, column=0, padx=10, pady=5, sticky=tk.W)
        self.oligo_coverage_var = tk.StringVar(value="0.8")
        ttk.Entry(oligo_params_frame, textvariable=self.oligo_coverage_var, width=10).grid(row=row, column=1, padx=10, pady=5, sticky=tk.W)
        
        ttk.Label(oligo_params_frame, text="Min Oligos Matched:").grid(row=row, column=2, padx=10, pady=5, sticky=tk.W)
        self.min_oligos_var = tk.StringVar(value="1")
        ttk.Entry(oligo_params_frame, textvariable=self.min_oligos_var, width=10).grid(row=row, column=3, padx=10, pady=5, sticky=tk.W)
        
        # Run Button and Status
        run_frame = ttk.Frame(scrollable_frame)
        run_frame.pack(fill=tk.X, padx=10, pady=15)
        
        self.run_button = ttk.Button(run_frame, text="Run Analysis", command=self._run_analysis)
        self.run_button.pack(side=tk.LEFT, padx=10)
        
        self.status_label = ttk.Label(run_frame, text="Ready")
        self.status_label.pack(side=tk.LEFT, padx=20)
        
        self.progress = ttk.Progressbar(run_frame, mode='indeterminate', length=200)
        self.progress.pack(side=tk.LEFT, padx=10)
        
        # Save/Load Configuration
        config_frame = ttk.Frame(scrollable_frame)
        config_frame.pack(fill=tk.X, padx=10, pady=5)
        
        ttk.Button(config_frame, text="Save Config", command=self._save_config).pack(side=tk.LEFT, padx=5)
        ttk.Button(config_frame, text="Load Config", command=self._load_config).pack(side=tk.LEFT, padx=5)
    
    def _setup_results_tab(self, parent):
        """Set up the results tab."""
        # Create paned window for summary and patterns
        paned = ttk.PanedWindow(parent, orient=tk.VERTICAL)
        paned.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        # Summary Frame
        summary_frame = ttk.LabelFrame(paned, text="Summary Statistics")
        paned.add(summary_frame, weight=1)
        
        self.summary_text = scrolledtext.ScrolledText(summary_frame, height=12, wrap=tk.WORD)
        self.summary_text.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)
        
        # Patterns Frame
        patterns_frame = ttk.LabelFrame(paned, text="Alignment Patterns")
        paned.add(patterns_frame, weight=2)
        
        # Patterns Treeview
        columns = ("pattern", "count", "mismatches", "matched_oligos", "examples")
        self.patterns_tree = ttk.Treeview(patterns_frame, columns=columns, show="headings", height=15)
        self.patterns_tree.heading("pattern", text="Pattern")
        self.patterns_tree.heading("count", text="Count")
        self.patterns_tree.heading("mismatches", text="Mismatches")
        self.patterns_tree.heading("matched_oligos", text="Matched Oligos")
        self.patterns_tree.heading("examples", text="Examples")
        
        self.patterns_tree.column("pattern", width=350, minwidth=200)
        self.patterns_tree.column("count", width=80, minwidth=60)
        self.patterns_tree.column("mismatches", width=100, minwidth=80)
        self.patterns_tree.column("matched_oligos", width=120, minwidth=100)
        self.patterns_tree.column("examples", width=250, minwidth=150)
        
        # Scrollbars for patterns
        y_scroll = ttk.Scrollbar(patterns_frame, orient=tk.VERTICAL, command=self.patterns_tree.yview)
        x_scroll = ttk.Scrollbar(patterns_frame, orient=tk.HORIZONTAL, command=self.patterns_tree.xview)
        self.patterns_tree.configure(yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set)
        
        self.patterns_tree.grid(row=0, column=0, sticky="nsew", padx=(5, 0), pady=5)
        y_scroll.grid(row=0, column=1, sticky="ns", pady=5, padx=(0, 5))
        x_scroll.grid(row=1, column=0, sticky="ew", padx=(5, 0))
        
        patterns_frame.columnconfigure(0, weight=1)
        patterns_frame.rowconfigure(0, weight=1)
        
        # Export buttons
        export_frame = ttk.Frame(parent)
        export_frame.pack(fill=tk.X, padx=5, pady=5)
        
        ttk.Button(export_frame, text="Export Results (JSON)", command=self._export_json).pack(side=tk.LEFT, padx=5)
        ttk.Button(export_frame, text="Export Results (Text)", command=self._export_text).pack(side=tk.LEFT, padx=5)
        ttk.Button(export_frame, text="Clear Results", command=self._clear_results).pack(side=tk.LEFT, padx=5)
    
    def _import_ref_fasta(self):
        """Import reference sequence from FASTA file."""
        filepath = filedialog.askopenfilename(
            title="Select FASTA File",
            filetypes=[
                ("FASTA files", "*.fasta *.fa *.fna *.fas"),
                ("All files", "*.*")
            ]
        )
        if not filepath:
            return
        
        try:
            sequences = []
            current_seq = []
            
            with open(filepath, 'r') as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    if line.startswith('>'):
                        if current_seq:
                            sequences.append("".join(current_seq))
                        current_seq = []
                    else:
                        seq_part = re.sub(r'\s+', '', line).upper()
                        current_seq.append(seq_part)
                
                if current_seq:
                    sequences.append("".join(current_seq))
            
            if sequences:
                # Use first sequence (or concatenate if multiple)
                if len(sequences) > 1:
                    response = messagebox.askyesno(
                        "Multiple Sequences",
                        f"Found {len(sequences)} sequences. Use only the first one?\n"
                        "(No = concatenate all)"
                    )
                    if response:
                        sequence = sequences[0]
                    else:
                        sequence = "".join(sequences)
                else:
                    sequence = sequences[0]
                
                self.ref_seq_text.delete("1.0", tk.END)
                self.ref_seq_text.insert("1.0", sequence)
                messagebox.showinfo("Success", f"Imported sequence ({len(sequence)} bp)")
            else:
                messagebox.showwarning("Warning", "No sequences found in file")
        except Exception as e:
            messagebox.showerror("Error", f"Failed to parse FASTA file:\n{str(e)}")
    
    def _clear_ref_seq(self):
        """Clear the reference sequence field."""
        self.ref_seq_text.delete("1.0", tk.END)
    
    def _validate_inputs(self):
        """Validate all inputs before running analysis."""
        errors = []
        
        # Check email
        email = self.email_var.get().strip()
        if not email:
            errors.append("Email is required")
        elif not re.match(r'^[a-zA-Z0-9._%+-]+@[a-zA-Z0-9.-]+\.[a-zA-Z]{2,}$', email):
            errors.append("Invalid email format")
        
        # Check tax ID
        tax_id = self.tax_id_var.get().strip()
        if not tax_id:
            errors.append("Taxonomy ID is required")
        elif not tax_id.isdigit():
            errors.append("Taxonomy ID must be a number")
        
        # Check dates
        try:
            datetime.strptime(self.date_from_var.get(), "%Y/%m/%d")
        except ValueError:
            errors.append("Invalid 'Date From' format (use YYYY/MM/DD)")
        
        try:
            datetime.strptime(self.date_to_var.get(), "%Y/%m/%d")
        except ValueError:
            errors.append("Invalid 'Date To' format (use YYYY/MM/DD)")
        
        # Check reference sequence
        ref_seq = self.ref_seq_text.get("1.0", tk.END).strip()
        if not ref_seq:
            errors.append("Reference sequence is required")
        
        # Check oligos
        oligos = self.oligo_table.get_oligos()
        if not oligos:
            errors.append("At least one oligo is required")
        
        # Check numeric values
        try:
            val = float(self.blast_identity_var.get())
            if not 0 <= val <= 100:
                errors.append("BLAST identity must be 0-100")
        except ValueError:
            errors.append("BLAST identity must be a number")
        
        try:
            val = float(self.blast_coverage_var.get())
            if not 0 <= val <= 100:
                errors.append("BLAST coverage must be 0-100")
        except ValueError:
            errors.append("BLAST coverage must be a number")
        
        try:
            val = float(self.oligo_coverage_var.get())
            if not 0 <= val <= 1:
                errors.append("Oligo coverage must be 0-1")
        except ValueError:
            errors.append("Oligo coverage must be a number")
        
        try:
            val = int(self.min_oligos_var.get())
            if val < 1:
                errors.append("Min oligos matched must be >= 1")
        except ValueError:
            errors.append("Min oligos matched must be an integer")
        
        try:
            int(self.blast_timeout_var.get())
        except ValueError:
            errors.append("BLAST timeout must be an integer")
        
        return errors
    
    def _run_analysis(self):
        """Run the BLAST oligo analysis."""
        if self.is_running:
            messagebox.showwarning("Warning", "Analysis already running")
            return
        
        if run_blast_oligo_analysis is None:
            messagebox.showerror(
                "Error",
                "Could not import blast_oligo_analyzer module.\n"
                "Make sure it is in the same directory or in your Python path."
            )
            return
        
        # Validate inputs
        errors = self._validate_inputs()
        if errors:
            messagebox.showerror("Validation Errors", "\n".join(errors))
            return
        
        # Prepare parameters
        params = {
            "email": self.email_var.get().strip(),
            "tax_id": self.tax_id_var.get().strip(),
            "date_from": self.date_from_var.get().strip(),
            "date_to": self.date_to_var.get().strip(),
            "reference_sequence": re.sub(r'\s+', '', self.ref_seq_text.get("1.0", tk.END)).upper(),
            "oligos": self.oligo_table.get_oligos(),
            "blast_identity": float(self.blast_identity_var.get()),
            "blast_coverage": float(self.blast_coverage_var.get()),
            "aligner_mode": self.aligner_mode_var.get(),
            "aligner_match_score": float(self.match_score_var.get()),
            "aligner_mismatch_score": float(self.mismatch_score_var.get()),
            "aligner_open_gap_score": float(self.open_gap_var.get()),
            "aligner_extend_gap_score": float(self.extend_gap_var.get()),
            "oligo_min_coverage": float(self.oligo_coverage_var.get()),
            "min_oligos_matched": int(self.min_oligos_var.get()),
            "blast_timeout": int(self.blast_timeout_var.get())
        }
        
        # Start analysis in background thread
        self.is_running = True
        self.run_button.config(state=tk.DISABLED)
        self.status_label.config(text="Running BLAST analysis...")
        self.progress.start(10)
        
        thread = threading.Thread(target=self._run_analysis_thread, args=(params,))
        thread.daemon = True
        thread.start()
    
    def _run_analysis_thread(self, params):
        """Run analysis in background thread."""
        try:
            result = run_blast_oligo_analysis(**params)
            self.root.after(0, lambda: self._analysis_complete(result))
        except Exception as e:
            self.root.after(0, lambda: self._analysis_error(str(e)))
    
    def _analysis_complete(self, result):
        """Handle completed analysis."""
        self.is_running = False
        self.run_button.config(state=tk.NORMAL)
        self.progress.stop()
        
        if result["success"]:
            self.status_label.config(text="Analysis complete!")
            self._display_results(result)
            self.notebook.select(1)  # Switch to results tab
        else:
            self.status_label.config(text="Analysis failed")
            messagebox.showerror("Analysis Error", result.get("error", "Unknown error"))
    
    def _analysis_error(self, error_msg):
        """Handle analysis error."""
        self.is_running = False
        self.run_button.config(state=tk.NORMAL)
        self.progress.stop()
        self.status_label.config(text="Error occurred")
        messagebox.showerror("Error", f"Analysis failed:\n{error_msg}")
    
    def _display_results(self, result):
        """Display analysis results."""
        # Store result for export
        self.last_result = result
        
        # Clear previous results
        self.summary_text.delete("1.0", tk.END)
        for item in self.patterns_tree.get_children():
            self.patterns_tree.delete(item)
        
        # Display summary
        stats = result.get("statistics", {})
        summary_lines = [
            "=" * 50,
            "ANALYSIS SUMMARY",
            "=" * 50,
            "",
            f"Total BLAST Hits: {stats.get('total_blast_hits', 0)}",
            f"Filtered BLAST Hits: {stats.get('filtered_blast_hits', 0)}",
            f"Sequences Aligned: {stats.get('sequences_aligned', 0)}",
            f"Alignment Rate: {stats.get('alignment_rate', 0):.2f}%",
            f"Sequences with Min Matches: {stats.get('sequences_with_min_matches', 0)}",
            "",
            "=" * 50,
            "PER-OLIGO STATISTICS",
            "=" * 50,
            ""
        ]
        
        for oligo_id, oligo_stats in result.get("per_oligo_stats", {}).items():
            summary_lines.extend([
                f"Oligo: {oligo_id}",
                f"  Total Matches: {oligo_stats.get('total_matches', 0)}",
                f"  Sense Matches: {oligo_stats.get('sense_matches', 0)}",
                f"  Antisense Matches: {oligo_stats.get('antisense_matches', 0)}",
                f"  Match Rate: {oligo_stats.get('match_rate', 0):.2f}%",
                ""
            ])
        
        self.summary_text.insert("1.0", "\n".join(summary_lines))
        
        # Display patterns
        for pattern_data in result.get("patterns", []):
            examples = ", ".join(pattern_data.get("examples", []))
            self.patterns_tree.insert("", tk.END, values=(
                pattern_data.get("pattern", ""),
                pattern_data.get("count", 0),
                pattern_data.get("total_mismatches", 0),
                pattern_data.get("matched_oligos", 0),
                examples
            ))
    
    def _clear_results(self):
        """Clear the results display."""
        self.summary_text.delete("1.0", tk.END)
        for item in self.patterns_tree.get_children():
            self.patterns_tree.delete(item)
        self.last_result = None
    
    def _export_json(self):
        """Export results as JSON."""
        if not hasattr(self, 'last_result') or self.last_result is None:
            messagebox.showwarning("Warning", "No results to export")
            return
        
        filepath = filedialog.asksaveasfilename(
            title="Save Results",
            defaultextension=".json",
            filetypes=[("JSON files", "*.json"), ("All files", "*.*")]
        )
        if filepath:
            try:
                with open(filepath, 'w') as f:
                    json.dump(self.last_result, f, indent=2)
                messagebox.showinfo("Success", f"Results saved to {filepath}")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to save: {str(e)}")
    
    def _export_text(self):
        """Export results as text."""
        if not hasattr(self, 'last_result') or self.last_result is None:
            messagebox.showwarning("Warning", "No results to export")
            return
        
        filepath = filedialog.asksaveasfilename(
            title="Save Results",
            defaultextension=".txt",
            filetypes=[("Text files", "*.txt"), ("All files", "*.*")]
        )
        if filepath:
            try:
                with open(filepath, 'w') as f:
                    f.write(self.summary_text.get("1.0", tk.END))
                    f.write("\n\nALIGNMENT PATTERNS\n")
                    f.write("=" * 80 + "\n\n")
                    
                    for pattern_data in self.last_result.get("patterns", []):
                        f.write(f"Pattern: {pattern_data.get('pattern', '')}\n")
                        f.write(f"  Count: {pattern_data.get('count', 0)}\n")
                        f.write(f"  Mismatches: {pattern_data.get('total_mismatches', 0)}\n")
                        f.write(f"  Matched Oligos: {pattern_data.get('matched_oligos', 0)}\n")
                        f.write(f"  Examples: {', '.join(pattern_data.get('examples', []))}\n\n")
                
                messagebox.showinfo("Success", f"Results saved to {filepath}")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to save: {str(e)}")
    
    def _save_config(self):
        """Save current configuration to a file."""
        config = {
            "email": self.email_var.get(),
            "tax_id": self.tax_id_var.get(),
            "date_from": self.date_from_var.get(),
            "date_to": self.date_to_var.get(),
            "reference_sequence": self.ref_seq_text.get("1.0", tk.END).strip(),
            "oligos": self.oligo_table.get_oligos(),
            "blast_identity": self.blast_identity_var.get(),
            "blast_coverage": self.blast_coverage_var.get(),
            "blast_timeout": self.blast_timeout_var.get(),
            "aligner_mode": self.aligner_mode_var.get(),
            "match_score": self.match_score_var.get(),
            "mismatch_score": self.mismatch_score_var.get(),
            "open_gap_score": self.open_gap_var.get(),
            "extend_gap_score": self.extend_gap_var.get(),
            "oligo_coverage": self.oligo_coverage_var.get(),
            "min_oligos_matched": self.min_oligos_var.get()
        }
        
        filepath = filedialog.asksaveasfilename(
            title="Save Configuration",
            defaultextension=".json",
            filetypes=[("JSON files", "*.json"), ("All files", "*.*")]
        )
        if filepath:
            try:
                with open(filepath, 'w') as f:
                    json.dump(config, f, indent=2)
                messagebox.showinfo("Success", f"Configuration saved to {filepath}")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to save: {str(e)}")
    
    def _load_config(self):
        """Load configuration from a file."""
        filepath = filedialog.askopenfilename(
            title="Load Configuration",
            filetypes=[("JSON files", "*.json"), ("All files", "*.*")]
        )
        if not filepath:
            return
        
        try:
            with open(filepath, 'r') as f:
                config = json.load(f)
            
            # Apply configuration
            self.email_var.set(config.get("email", ""))
            self.tax_id_var.set(config.get("tax_id", ""))
            self.date_from_var.set(config.get("date_from", "2020/01/01"))
            self.date_to_var.set(config.get("date_to", ""))
            
            self.ref_seq_text.delete("1.0", tk.END)
            self.ref_seq_text.insert("1.0", config.get("reference_sequence", ""))
            
            if "oligos" in config:
                self.oligo_table.set_oligos(config["oligos"])
            
            self.blast_identity_var.set(config.get("blast_identity", "70.0"))
            self.blast_coverage_var.set(config.get("blast_coverage", "50.0"))
            self.blast_timeout_var.set(config.get("blast_timeout", "300"))
            self.aligner_mode_var.set(config.get("aligner_mode", "local"))
            self.match_score_var.set(config.get("match_score", "2.0"))
            self.mismatch_score_var.set(config.get("mismatch_score", "-1.0"))
            self.open_gap_var.set(config.get("open_gap_score", "-2.0"))
            self.extend_gap_var.set(config.get("extend_gap_score", "-0.5"))
            self.oligo_coverage_var.set(config.get("oligo_coverage", "0.8"))
            self.min_oligos_var.set(config.get("min_oligos_matched", "1"))
            
            messagebox.showinfo("Success", "Configuration loaded")
        except Exception as e:
            messagebox.showerror("Error", f"Failed to load configuration:\n{str(e)}")


def main():
    """Main entry point."""
    root = tk.Tk()
    app = BlastOligoAnalyzerGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()
